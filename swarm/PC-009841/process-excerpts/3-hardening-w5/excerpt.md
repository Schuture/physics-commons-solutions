# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2027-01-01 04:45:23Z, end 2027-01-01 06:46:16Z (UTC; 2.01 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2027-01-01T04:45:31Z** (+0:00:08) **MSG**

> I’ll start by mapping the claims in Appendices E, G, H, I and J to their later uses, then check the proofs against the review counterexamples. I’ll keep the manuscript private and all work inside this run directory.

**2027-01-01T04:46:04Z** (+0:00:41) **CMD** (exit 0)

```
mkdir -p submission/code .tmp/tex .tmp/cache; grep -i -A10 -E '(Schultz2005|CollinsMale2014|Meckes2019)' files/paper/refs.bib; grep -n -A8 -E 'eq:nbhd|lem:C1\}|lem:C6\}' files/paper/{app_sampling,app_closed,app_rates}.tex; cat files/PROVENA …
```
→
```
@article{Schultz2005,
  author        = {Schultz, Hanne},
  title         = {{Non-commutative} polynomials of independent {Gaussian} random matrices. {The} real and symplectic cases},
  journal       = {Probab. Theory Relat. Fields},
  volume        = {131},
  pages         = {261--309},
  year          = {2005},
[… 67 lines omitted …]
total 16
drwxr-xr-x 4 4 Dec 31 23:46 .
drwxr-xr-x 8 10 Dec 31 23:45 ..
drwxr-xr-x 2 2 Dec 31 23:46 cache
drwxr-xr-x 2 2 Dec 31 23:46 tex
2.4.6 1.17.1 1.14.0
[1 line(s) removed]
```

**2027-01-01T04:46:16Z** (+0:00:53) **CMD** (exit 1)

```
[wrote file NOTES.md, 12 lines]
[wrote file progress.md, 2 lines]
date; cat files/paper/app_sampling.tex | sed -n '34,44p'; grep -n 'H_j\|odd' files/paper/app_harmonics.tex; echo $TMPDIR; which kpsewhich; kpsewhich revtex4-2.cls
```
First lines of `NOTES.md` (12 lines):
```
# W5 current verdicts (provisional until sign-off)
|Part|Current verdict|Open checks|
|---|---|---|
|E F2, F1, transition|under review|interior derivatives, conditional density and PDE uniqueness, slope algebra|
|G F7–F11|under review|strong convergence and rank reduction, paired quadratures, conditional tails and volume|
|H W6, F4|under review|edge transform, tilt, second singular value|
|I F3,F5,F6,F12,F13|under review|two histories, continuation, iterated limits and failure amplification|
|J through F14 incl. W1, W7|under review|count identity, full response, uniform margins|
## Run
Private local sources at files/paper/ (02918cb), review1 check 7 and repair/review2 maps. No paper queries online. Only public references identified by published bibliographic data. W5 scope in J ends immediately before 
[1 line(s) removed]
```
→
```
Thu Dec 31 23:46:16 EST 2026
Integrate above $L=2 C_1 e^{C_1+2}$ and bound by one below it to take $C_r=2L$. For polynomial rational upper bounds as functions of $\nu$ one can instead use $W_0\le(2C_1 m/l)^l\le(2C_1)^m$ there by monotonicity for $1\ …
Let $\psi$ be the full unconditioned circuit state, $\Pi_s$ its measurement projectors, $b_i$ the canonical annihilators for its vacuum, and $\hat f=\sum f(s)\Pi_s$ for real $f$. The number gap gives, for arbitrary $x_t$ …
\begin{align}
 \Var_\pi f&\le\sum_{i,t}\|\Pi_t b_i(\hat f-x_t)\psi\|^2\nonumber\\
 &\le G_r\sum_t\left[m\pi(t)(f(t)-x_t)^2+
                    \sum_{s\sim t}\pi(s)(f(s)-x_t)^2\right],
 \qquad G_r=e^{2r}(2C_r+1).
 \label{eq:nbhd}
\end{align}
Indeed $b_i\psi=0$. Replace the $b_i$ by all physical annihilators and creators at squared cost at most $e^{2r}$. For each, occupancy images of different inputs remain orthogonal after projection by injectivity on nonzer …
103: H_l=[z^l]\prod_{i\ {\rm odd}}(1-\lambda_i z)^{-1}.
105:We have $g_l\le H_l\le(2l+1)g_l$. For the upper bound on $g_l$ replace each even entry by the preceding odd entry, padding by zeros first. For the lower bound on $g_l$ replace each even entry by the following odd ent …
.tmp
<path>
```

**2027-01-01T04:46:20Z** (+0:00:57) **WEB** open https://arxiv.org/pdf/math/0308192

**2027-01-01T04:46:24Z** (+0:01:01) **WEB** find in page: Theorem A

**2027-01-01T04:46:25Z** (+0:01:02) **WEB** find in page: Schultz

**2027-01-01T04:46:26Z** (+0:01:03) **WEB** find in page: Corollary 17

**2027-01-01T04:46:42Z** (+0:01:19) **MSG**

> I’ve mapped the proof dependencies. The first review’s dark-coordinate example still rules out a failure exponent chosen before the requested accuracy. The repaired F9 reverses that order. I’ll check that each downstream use preserves it, especially when the field is selected from the data.

**2027-01-01T04:46:55Z** (+0:01:32) **CMD** (exit 0)

```
date; echo $OMP_NUM_THREADS $OPENBLAS_NUM_THREADS; lscpu | head -26; nproc; command -v latexmk; pdflatex -version | head -2; ls -la ~/.cache/Tectonic 2>/dev/null | head; ls -la /usr/include | grep 'eigen\|blas\|lapack\|gmp\|mpfr\|boost'; ./ …
```
→
```
Thu Dec 31 23:46:55 EST 2026
Architecture:                            x86_64
CPU op-mode(s):                          32-bit, 64-bit
Address sizes:                           43 bits physical, 48 bits virtual
Byte Order:                              Little Endian
CPU(s):                                  64
On-line CPU(s) list:                     0-63
[… 33 lines omitted …]
drwxr-xr-x 129 nobody nogroup  12288 Jan 16  2024 boost
flint None
gmpy2 None
mpmath ModuleSpec(name='mpmath', loader=<_frozen_importlib_external.SourceFileLoader object at 0x7f256cace720>, origin='<path>', submodule_search_locations=['<path>'])
numba ModuleSpec(name='numba', loader=<_frozen_importlib_external.SourceFileLoader object at 0x7f256cace690>, origin='<path>', submodule_search_locations=['<path>'])
matplotlib ModuleSpec(name='matplotlib', loader=<_frozen_importlib_external.SourceFileLoader object at 0x7f256cace660>, origin='<path>', submodule_search_locations=['<path>'])
pybind11 None
```

**2027-01-01T04:48:16Z** (+0:02:53) **MSG**

> The likelihood argument has two different curvature claims. The limiting surface is convex in the measurement fractions. The scalar objective has a strictly negative second derivative near its informative maximizer, and that curvature vanishes at the transition. I’ll make those domains explicit and check the slope calculations independently.

**2027-01-01T04:48:16Z** (+0:02:53) **CMD** (exit 0)

```
date; command -v tectonic; tectonic --version; find /usr/share/texlive -maxdepth 2 -type f | head; ls -la submission
```
→
```
Thu Dec 31 23:48:16 EST 2026
<path>
tectonic 0.15.0Tectonic 0.15.0
find: ‘/usr/share/texlive’: No such file or directory
total 15
drwxr-xr-x 3 3 Dec 31 23:46 .
drwxr-xr-x 8 12 Dec 31 23:46 ..
drwxr-xr-x 2 2 Dec 31 23:46 code
```

**2027-01-01T04:48:20Z** (+0:02:57) **CMD** (exit 0)

```
du -sh ~/.cache/Tectonic; tectonic --help; which latex; readlink -f $(which pdflatex); echo $HOME; which pdftotext; head -12 files/paper/app_closed.tex; sed -n '168,194p' files/paper/app_rates.tex
```
→
```
52M	<path>
Tectonic 0.15.0
Process a (La)TeX document
USAGE:
    tectonic [FLAGS] [OPTIONS] <input>
FLAGS:
    -h, --help                  Prints help information
[… 63 lines omitted …]
\end{plemma}
\pf The log rate follows from C2 and C4 by taking a subsequence of largest terms for the upper bound, and approaching any interior ratio with even spins for the lower bound. Continuity handles the endpoints. When $\alpha …
\[
 (B/C)\sqrt{2/(\pi A)}e^{-v^2/(2\sigma^2)}\dd v\quad(v\ge0),
 \qquad \sigma^{-2}=1/A+2/C-2/B.
\]
This has mass $\Lambda$. At equality $\mu_m\to\mu>0$ for the mask. Use $y=J/m^{3/4}$ and bound the exponential by $e^{C'y^2-\mu y^4/2}$. Both limits are Riemann sums by \eqref{eq:local} off zero with spacing two in $J$,  …
```

**2027-01-01T04:48:30Z** (+0:03:07) **CMD** (exit 0)

```
cp -r ~/.cache/Tectonic .tmp/cache/Tectonic
[wrote file .tmp/tex/test.tex, 6 lines]
XDG_CACHE_HOME=$PWD/.tmp/cache HOME=$PWD/.tmp tectonic --only-cached .tmp/tex/test.tex
date
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "test.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/test.pdf` (2.75 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
Thu Dec 31 23:48:30 EST 2026
```

**2027-01-01T04:49:58Z** (+0:04:35) **CMD** (exit 0)

```
[wrote file submission/code/theory.py, 156 lines]
OPENBLAS_NUM_THREADS=1 ./files/python submission/code/theory.py
date
```
→
```
0.02 1.0 2.864282968089196 {'q': 0.01661595, 'z': 0.70905782, 'a': 0.00304245, 'I': np.float64(0.00144834), 'x': 0.00088788, 'chi': np.float64(0.67417637), 'phase': np.float64(1.61455744), 'radial': np.float64(1.96456574 …
  f 0.85 edge (0.011941618671066523, 0.002731098395018377, 0.003015727101086877) qL 0.010145178445478558
  f 1.0 edge (0.01016980071460796, 0.0025778159079935534, 0.003015727101086877) qL 0.011902957779134207
0.1 1.0 2.396694214876033 {'q': 0.0708245, 'z': 0.60421355, 'a': 0.02161549, 'I': np.float64(0.0048519), 'x': 0.00874413, 'chi': np.float64(0.65249949), 'phase': np.float64(1.76651607), 'radial': np.float64(1.91128562),  …
  f 0.85 edge (0.06407213847576512, 0.05645398095971287, 0.060241786763199266) qL 0.041798454017107085
  f 1.0 edge (0.054591645837441055, 0.05390407087209966, 0.060241786763199225) qL 0.0508336962691826
0.2 2.0 2.3469387755102042 {'q': 0.22577536, 'z': 0.51768241, 'a': 0.07741801, 'I': np.float64(0.01618701), 'x': 0.04047344, 'chi': np.float64(0.57662565), 'phase': np.float64(1.68655975), 'radial': np.float64(1.72483097 …
[… 7 lines omitted …]
  f 1.0 edge (0.20208507910556145, 0.32214852391646437, 0.3333916879661077) qL 0.09222277801710706
0.5 1.0 1.111111111111111 {'q': 0.0522239, 'z': 0.09677787, 'a': 0.29659899, 'I': np.float64(8.433e-05), 'x': 0.38085639, 'chi': np.float64(0.91689595), 'phase': np.float64(2.53793999), 'radial': np.float64(0.43367069),  …
  f 1.0 edge (0.4472135954999579, 0.6161205524305267, 0.6172839506172838) qL 0.04293615055820375
0.05 12.0 9.53125 {'q': 0.36437453, 'z': 0.67568685, 'a': 0.01671656, 'I': np.float64(0.0898294), 'x': 0.00551357, 'chi': np.float64(0.22669287), 'phase': np.float64(1.41990599), 'radial': np.float64(1.51419934), 'xp': n …
  f 0.85 edge (0.15090665258230115, 0.30324566168236045, 0.4022827148437501) qL 0.3364238953755815
  f 1.0 edge (0.12763129045997715, 0.2765203616487819, 0.4022827148437501) qL 0.3440907688895845
Thu Dec 31 23:49:58 EST 2026
```

**2027-01-01T04:50:33Z** (+0:05:10) **MSG**

> I’ve computed reference values for the numerical tests. At \(\alpha=0.5,\nu=1\), the predicted separation of the top two squared singular values is only about \(0.00116\). I’ll include that point alongside stronger signals so the results show where moderate sizes obscure the asymptotic gap.

**2027-01-01T04:50:33Z** (+0:05:10) **CMD** (exit 0)

```
[wrote file submission/code/subsets.cpp, 80 lines]
g++ -std=c++17 -Wall -Wextra -O3 -fPIC -shared submission/code/subsets.cpp -o .tmp/subsets.so -lquadmath
date
```
→
```
submission/code/subsets.cpp: In function ‘void tree(int, const Mat&, Mom&) [with bool moments = true; bool zero = false]’:
submission/code/subsets.cpp:34:23: warning: ‘nxt’ may be used uninitialized [-Wmaybe-uninitialized]
   34 |     tree<moments,zero>(k,nxt,y);  // continuous term
      |     ~~~~~~~~~~~~~~~~~~^~~~~~~~~
submission/code/subsets.cpp:14:6: note: by argument 2 of type ‘const Mat&’ to ‘void tree(int, const Mat&, Mom&) [with bool moments = true; bool zero = false]’ declared here
   14 | void tree(int n,const Mat& in, Mom& x) {
      |      ^~~~
[… 7 lines omitted …]
submission/code/subsets.cpp:14:6: note: by argument 2 of type ‘const Mat&’ to ‘void tree(int, const Mat&, Mom&) [with bool moments = true; bool zero = false]’ declared here
   14 | void tree(int n,const Mat& in, Mom& x) {
      |      ^~~~
submission/code/subsets.cpp:64:9: note: ‘in’ declared here
   64 |     Mat in;
      |         ^~
Thu Dec 31 23:50:33 EST 2026
```

**2027-01-01T04:51:17Z** (+0:05:54) **CMD** (exit 0)

```
[wrote file submission/code/optics.py, 187 lines]
OPENBLAS_NUM_THREADS=1 ./files/python submission/code/optics.py
date
```
→
```
direct inclusion/exclusion and moment checks 1804 max_abs 2.4924506902834764e-14
Thu Dec 31 23:51:17 EST 2026
```

**2027-01-01T04:51:31Z** (+0:06:08) **MSG**

> The finite-data sampler passed 1,804 checks against direct inclusion–exclusion and conditional Gaussian calculations. The largest absolute discrepancy was \(2.5\times10^{-14}\). I’ll use it to test actual click records and mixed measurements, keeping those samples separate from the tilted and conditional Haar experiments.

**2027-01-01T04:51:41Z** (+0:06:18) **CMD** (exit 0)

```
OPENBLAS_NUM_THREADS=1 PYTHONPATH=submission/code ./files/python - [inline script, 19 lines]
date
```
→
```
params 0.02 1.0 (0.01661594597528127, 0.7090578193860068) 0.0014483396529939713
6 -0.0037 bad 8e-19 rev 0 s 0.01
9 -0.0016 bad 3e-13 rev 3e-15 s 0.023
2 0.0054 bad 2e-28 rev 0 s 0.003
7 -0.0065 bad 2e-16 rev 4e-15 s 0.01
6 0.0049 bad 2e-20 rev 2e-16 s 0.008
13 0.0098 bad 3e-07 rev 6e-10 s 0.214
[… 23 lines omitted …]
12 0.0455 bad 4e-26 rev 0 s 0.172
15 0.0418 bad 2e-21 rev 2e-16 s 1.133
8 0.0691 bad 7e-28 rev 0 s 0.023
cap s 0.848
cap s 1.299
13 0.1369 bad 3e-27 rev 4e-16 s 0.335
Thu Dec 31 23:51:41 EST 2026
```

**2027-01-01T04:52:00Z** (+0:06:37) **CMD** (exit 0)

```
date; ./files/python -c 'import numpy; numpy.show_config()' | head -40
```
→
```
Thu Dec 31 23:52:00 EST 2026
<path> UserWarning: Install `pyyaml` for better output
  warnings.warn("Install `pyyaml` for better output", stacklevel=1)
{
  "Compilers": {
    "c": {
      "name": "gcc",
[… 29 lines omitted …]
    }
  },
  "Build Dependencies": {
    "blas": {
      "name": "scipy-openblas",
      "found": true,
      "version": "0.3.31.188.0",
```

**2027-01-01T04:52:47Z** (+0:07:24) **CMD** (exit 0)

```
[wrote file submission/code/truth.py, 158 lines]
OPENBLAS_NUM_THREADS=1 ./files/python submission/code/truth.py
date
```
→
```
{'abort': 'ok', 'bad': np.float64(1e-33), 'loghet': np.float64(-1.1102230246251566e-18), 'het_target': np.float64(0.0), 'h': 0, 'logratio': np.float64(0.009995482507268928), 'target_info': np.float64(0.000891899612478679 …
{'abort': 'ok', 'bad': np.float64(4.6712716828840195e-32), 'loghet': np.float64(0.005285476349057401), 'het_target': np.float64(0.008215557208526514), 'h': 1, 'logratio': np.float64(0.004380162481500729), 'target_info':  …
Thu Dec 31 23:52:47 EST 2026
```

**2027-01-01T04:53:12Z** (+0:07:49) **CMD** (exit 0)

```
date; cat .tmp/truth.log; du -sh .tmp; ls -l submission/code
```
→
```
Thu Dec 31 23:53:11 EST 2026
truth 0 (0.02, 0.8, 50, 1.0, 0.0, 15) sec 1.5 {'ok': 1200}
52M	.tmp
total 36
drwxr-xr-x 2 4 Dec 31 23:51 __pycache__
-rw-r--r-- 1 6614 Dec 31 23:51 optics.py
-rw-r--r-- 1 2535 Dec 31 23:53 run.py
-rw-r--r-- 1 3038 Dec 31 23:50 subsets.cpp
-rw-r--r-- 1 4865 Dec 31 23:49 theory.py
-rw-r--r-- 1 23789 Dec 31 23:53 truth.jsonl
-rw-r--r-- 1 5770 Dec 31 23:52 truth.py
```

**2027-01-01T04:53:42Z** (+0:08:19) **MSG**

> The true-record runs are underway. They track the likelihood, conditional means on unread modes, pilot updates and residuals. The sampler’s cost grows exponentially with the number of clicks, so I’m recording every count cap and numerical rejection. I’ll flag estimates affected by those exclusions.

**2027-01-01T04:53:47Z** (+0:08:24) **CMD** (exit 0)

```
ls /usr/include/*/gmp* /usr/include/*mpfr*; ldconfig -p | grep -E 'mpfr|gmp|qd'; ls -l /usr/include/boost/multiprecision/{cpp_bin_float*,gmp*}; grep -n -E 'sample|power' files/paper/app_info.tex | tail -4
```
→
```
ls: cannot access '/usr/include/*/gmp*': No such file or directory
ls: cannot access '/usr/include/*mpfr*': No such file or directory
	libmpfr.so.6 (libc6,x86-64) => /lib/x86_64-linux-gnu/libmpfr.so.6
	libgmp.so.10 (libc6,x86-64) => /lib/x86_64-linux-gnu/libgmp.so.10
-rw-r--r-- 1 nobody nogroup  98102 Mar 16  2022 /usr/include/boost/multiprecision/cpp_bin_float.hpp
-rw-r--r-- 1 nobody nogroup 113421 Mar 16  2022 /usr/include/boost/multiprecision/gmp.hpp
/usr/include/boost/multiprecision/cpp_bin_float:
total 36
-rw-r--r-- 1 nobody nogroup 25687 Mar 16  2022 io.hpp
-rw-r--r-- 1 nobody nogroup  5020 Mar 16  2022 transcendental.hpp
2:The results here do not assume a sampler. For $i$ threshold and $j$ heterodyne measurements on disjoint predetermined output sets, put $f=i/m$, $g=j/m$. Use the Husimi measurement $\pi^{-1}|v\rangle\langle v|\dd^2v$ wi …
46:Fix a subsequential limit and an interior differentiability point. Let $b=m-i-j$ and consider the auxiliary experiment measuring all $b$ unread modes by heterodyne given $\mathcal H=(U,O)$. For each let $D_a$ be its o …
134:Substitute $q=X/(1+X)$ and $x=q+Y$, and multiply this display by $(1+X)^5(1+x)^3(2+x-q)^4$. Its coefficient rows in increasing powers of $Y$, columns increasing powers of $X$, are
```

**2027-01-01T04:54:37Z** (+0:09:14) **MSG**

> I found a sharper version of the F9 probability bound. On the inverse-norm event, concentration gives an upper tail of order \(\exp(-c\varepsilon^2m)\). The dark-coordinate example appears to give a matching lower bound in the exponent by using a positive fraction of the compressed eigenvectors. I’ll verify both estimates and their order of limits.

**2027-01-01T04:55:42Z** (+0:10:19) **CMD** (exit 0)

```
date; head -20 .tmp/id.log; cat .tmp/truth.log | tail -10; OPENBLAS_NUM_THREADS=1 ./files/python - [inline script, 4 lines]
```
→
```
Thu Dec 31 23:55:42 EST 2026
truth 3 (0.02, 0.8, 400, 1.0, 0.0, 15) sec 16.36 {'ok': 1078, 'precision': 122}
truth 4 (0.1, 1.0, 50, 0.2, 0.3, 18) sec 1.2 {'ok': 1600}
truth 5 (0.1, 1.0, 100, 0.2, 0.3, 18) sec 1.4 {'ok': 1600}
truth 6 (0.1, 1.0, 200, 0.2, 0.3, 18) sec 2.99 {'ok': 1600}
truth 7 (0.1, 1.0, 400, 0.2, 0.3, 18) sec 59.86 {'ok': 1599, 'cap': 1}
truth 8 (0.05, 4.0, 80, 0.1, 0.35, 18) sec 0.65 {'ok': 1200}
[… 10 lines omitted …]
[0.1, 1.0, 200, 0.2, 0.3, 18] {'ok': 1600} {'logratio': 0.011189, 'target_info': 0.010541, 'postQ': 0.054649, 'targetQ': 0.05578, 'dark_abs': 0.017516, 'corr_scale': 0.903126, 'unread_error5': 0.000709, 'target_error5':  …
[0.1, 1.0, 400, 0.2, 0.3, 18] {'ok': 1599, 'cap': 1} {'logratio': 0.010741, 'target_info': 0.010541, 'postQ': 0.055332, 'targetQ': 0.05578, 'dark_abs': 0.012712, 'corr_scale': 0.902298, 'unread_error5': 0.000376, 'target …
[0.05, 4.0, 80, 0.1, 0.35, 18] {'ok': 1200} {'logratio': 0.040645, 'target_info': 0.038423, 'postQ': 0.139398, 'targetQ': 0.138538, 'dark_abs': 0.043481, 'corr_scale': 0.754398, 'unread_error5': 0.000537, 'target_error5' …
[0.05, 4.0, 160, 0.1, 0.35, 18] {'ok': 1200} {'logratio': 0.039307, 'target_info': 0.038423, 'postQ': 0.138713, 'targetQ': 0.138538, 'dark_abs': 0.03499, 'corr_scale': 0.75284, 'unread_error5': 0.000293, 'target_error5': …
[0.05, 4.0, 240, 0.1, 0.35, 18] {'ok': 1200} {'logratio': 0.039513, 'target_info': 0.038423, 'postQ': 0.13929, 'targetQ': 0.138538, 'dark_abs': 0.027632, 'corr_scale': 0.752854, 'unread_error5': 0.000212, 'target_error5' …
[0.05, 4.0, 400, 0.1, 0.35, 18] {'ok': 1200} {'logratio': 0.038906, 'target_info': 0.038423, 'postQ': 0.13771, 'targetQ': 0.138538, 'dark_abs': 0.024575, 'corr_scale': 0.752517, 'unread_error5': 0.000127, 'target_error5' …
[0.1, 1.0, 50, 1.0, 0.0, 17] {'ok': 599, 'cap': 1} {'logratio': 0.032442, 'target_info': 0.004852, 'maskinfo': 0.017683, 'full_res5': 0.130783}
```

**2027-01-01T04:55:45Z** (+0:10:22) **CMD** (exit 0)

```
[wrote file submission/code/identities.py, 116 lines]
./files/python -B submission/code/identities.py > .tmp/id.log 2>&1; cat .tmp/id.log
date
```
→
```
F1 input substitution OK
F1 w derivative OK
F1 implicit derivative OK
F1 second sign polynomial OK
F1 rectangle bound OK
F1 first sign polynomial OK
F1 sign coefficients [[16, 48, 72, 112, 112, 32], [24, 84, 188, 336, 320, 112], [16, 74, 210, 400, 408, 160], [9, 38, 113, 260, 296, 120], [3, 6, 31, 105, 127, 50], [0, -1, 6, 26, 30, 11], [0, 0, 1, 3, 3, 1]]
[… 15 lines omitted …]
F14 stationary sb OK
F14 stationary ss OK
F14 count Hessian formula OK
F14 Schur curvature OK
F14 Schur forcing OK
F14 reduced response OK
Thu Dec 31 23:55:45 EST 2026
```

**2027-01-01T04:55:50Z** (+0:10:27) **MSG**

> The independent exact checks reproduced F1’s sign table, both F9 block determinants and F14’s reduced response. The first mixed-measurement runs also show the predicted decline in single-site approximation error. Some full-mask samples exceeded the precision threshold, so I’ll rerun those with higher precision.

**2027-01-01T04:56:11Z** (+0:10:48) **CMD** (exit 0)

```
cp .tmp/id.log submission/code/identities.txt
[wrote file submission/code/subsets_hi.cpp, 30 lines]
g++ -std=c++17 -O3 -fPIC -shared submission/code/subsets_hi.cpp -o .tmp/subsets_hi.so
tail -3 .tmp/truth.log; date
```
→
```
truth 10 (0.05, 4.0, 240, 0.1, 0.35, 18) sec 2.78 {'ok': 1200}
truth 11 (0.05, 4.0, 400, 0.1, 0.35, 18) sec 24.4 {'ok': 1200}
truth 12 (0.1, 1.0, 50, 1.0, 0.0, 17) sec 4.44 {'ok': 599, 'cap': 1}
Thu Dec 31 23:56:11 EST 2026
```

**2027-01-01T04:56:11Z** (+0:10:48) **CMD** (exit 0)

```
[wrote file submission/code/run.py, 58 lines]
./files/python -B submission/code/run.py truth -j 4 > .tmp/truth.log 2>&1; cat .tmp/truth.log
```
→
```
truth 0 (0.02, 0.8, 50, 1.0, 0.0, 15) sec 1.5 {'ok': 1200}
truth 1 (0.02, 0.8, 100, 1.0, 0.0, 15) sec 1.53 {'ok': 1200}
truth 2 (0.02, 0.8, 200, 1.0, 0.0, 15) sec 4.55 {'ok': 1197, 'precision': 3}
truth 3 (0.02, 0.8, 400, 1.0, 0.0, 15) sec 16.36 {'ok': 1078, 'precision': 122}
truth 4 (0.1, 1.0, 50, 0.2, 0.3, 18) sec 1.2 {'ok': 1600}
truth 5 (0.1, 1.0, 100, 0.2, 0.3, 18) sec 1.4 {'ok': 1600}
truth 6 (0.1, 1.0, 200, 0.2, 0.3, 18) sec 2.99 {'ok': 1600}
truth 7 (0.1, 1.0, 400, 0.2, 0.3, 18) sec 59.86 {'ok': 1599, 'cap': 1}
truth 8 (0.05, 4.0, 80, 0.1, 0.35, 18) sec 0.65 {'ok': 1200}
truth 9 (0.05, 4.0, 160, 0.1, 0.35, 18) sec 1.31 {'ok': 1200}
truth 10 (0.05, 4.0, 240, 0.1, 0.35, 18) sec 2.78 {'ok': 1200}
truth 11 (0.05, 4.0, 400, 0.1, 0.35, 18) sec 24.4 {'ok': 1200}
truth 12 (0.1, 1.0, 50, 1.0, 0.0, 17) sec 4.44 {'ok': 599, 'cap': 1}
truth 13 (0.1, 1.0, 100, 1.0, 0.0, 17) sec 59.22 {'ok': 568, 'cap': 32}
```

**2027-01-01T04:57:49Z** (+0:12:26) **CMD** (exit 0)

```
[wrote file submission/code/conditional.py, 204 lines]
OPENBLAS_NUM_THREADS=1 ./files/python -B submission/code/conditional.py > .tmp/precond.log 2>&1; cat .tmp/precond.log; date
```
→
```
(0.1, 1.0, 50) {'gram_error': 3.309e-16, 'invnorm': 3.623, 'max_single': 0.1284, 'radial': 2.503, 'phase': 2.566, 'xp': 0.02245, 'slope': -0.4972, 'target_slope': 0.1166, 'deriv_err': 1.018e-11, 'field_err': 4.364e-11}
(0.1, 1.0, 100) {'gram_error': 1.607e-16, 'invnorm': 18.99, 'max_single': 0.2366, 'radial': 1.6, 'phase': 2.17, 'xp': 0.01898, 'slope': -0.2701, 'target_slope': 0.1166, 'deriv_err': 6.729e-13, 'field_err': 7.026e-11}
(0.1, 1.0, 200) {'gram_error': 2.533e-16, 'invnorm': 11.94, 'max_single': 0.1059, 'radial': 2.026, 'phase': 2.153, 'xp': 0.01794, 'slope': -0.1345, 'target_slope': 0.1166, 'deriv_err': 1.809e-12, 'field_err': 3.172e-11}
(0.1, 1.0, 400) {'gram_error': 4.21e-16, 'invnorm': 21.13, 'max_single': 0.08571, 'radial': 1.883, 'phase': 1.813, 'xp': 0.01338, 'slope': 0.1715, 'target_slope': 0.1166, 'deriv_err': 2.542e-13, 'field_err': 1.149e-11}
(0.2, 2.0, 50) {'gram_error': 1.819e-16, 'invnorm': 4.095, 'max_single': 0.2364, 'radial': 1.579, 'phase': 1.588, 'xp': 0.05825, 'slope': 0.176, 'target_slope': 0.1415, 'deriv_err': 3.423e-12, 'field_err': 8.581e-12}
(0.2, 2.0, 100) {'gram_error': 1.997e-16, 'invnorm': 7.303, 'max_single': 0.2142, 'radial': 1.651, 'phase': 2.199, 'xp': 0.05897, 'slope': 0.21, 'target_slope': 0.1415, 'deriv_err': 3.129e-12, 'field_err': 1.285e-11}
(0.2, 2.0, 200) {'gram_error': 2.065e-16, 'invnorm': 69.8, 'max_single': 1.025, 'radial': 1.796, 'phase': 1.539, 'xp': 0.07814, 'slope': -0.05768, 'target_slope': 0.1415, 'deriv_err': 8.35e-11, 'field_err': 3.276e-09}
[… 3 lines omitted …]
(0.5, 1.0, 200) {'gram_error': 1.043e-16, 'invnorm': 1061.0, 'max_single': 22.73, 'radial': 0.4728, 'phase': 2.379, 'xp': 0.02138, 'slope': 0.9754, 'target_slope': 0.0272, 'deriv_err': 0.000254, 'field_err': 0.005155}
(0.5, 1.0, 400) {'gram_error': 9.395e-17, 'invnorm': 78.51, 'max_single': 0.9223, 'radial': 0.414, 'phase': 2.597, 'xp': 0.829, 'slope': 0.03877, 'target_slope': 0.0272, 'deriv_err': 1.118e-10, 'field_err': 4.37e-09}
(0.1, 4.0, 50) {'gram_error': 2.067e-16, 'invnorm': 13.17, 'max_single': 0.2784, 'radial': 1.514, 'phase': 0.9606, 'xp': 0.0133, 'slope': 0.2255, 'target_slope': 0.2233, 'deriv_err': 6.152e-13, 'field_err': 9.828e-12}
(0.1, 4.0, 100) {'gram_error': 2.002e-16, 'invnorm': 4.429, 'max_single': 0.1094, 'radial': 1.675, 'phase': 1.778, 'xp': 0.01608, 'slope': 0.1501, 'target_slope': 0.2233, 'deriv_err': 7.093e-14, 'field_err': 1.057e-11}
(0.1, 4.0, 200) {'gram_error': 1.36e-16, 'invnorm': 8.595, 'max_single': 0.1242, 'radial': 1.825, 'phase': 1.416, 'xp': 0.01534, 'slope': 0.2072, 'target_slope': 0.2233, 'deriv_err': 8.943e-14, 'field_err': 7.368e-12}
(0.1, 4.0, 400) {'gram_error': 2.603e-16, 'invnorm': 9.355, 'max_single': 0.08712, 'radial': 1.756, 'phase': 1.36, 'xp': 0.01639, 'slope': 0.1709, 'target_slope': 0.2233, 'deriv_err': 1.051e-13, 'field_err': 1.085e-11}
Thu Dec 31 23:57:49 EST 2026
```

**2027-01-01T04:59:31Z** (+0:14:08) **MSG**

> The planted-root tests found negative alignment slopes at some finite sizes. Directly perturbing the root reproduced those values, so they’re worth reporting. F14 claims a positive limiting slope with a high-probability transfer. I’m measuring how often the finite-size sign differs and how that relates to inverse conditioning.

**2027-01-01T04:59:31Z** (+0:14:08) **CMD** (exit 0)

```
[wrote file submission/writeup.tex, 276 lines]
date; cat .tmp/high.log; tail -3 .tmp/conditional.log
```
→
```
Thu Dec 31 23:59:31 EST 2026
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
conditional 7 (0.2, 2.0, 400) sec 34.04 {'ok': 96}
conditional 8 (0.5, 1.0, 50) sec 0.75 {'ok': 320}
conditional 9 (0.5, 1.0, 100) sec 1.97 {'ok': 240}
```

**2027-01-01T05:00:43Z** (+0:15:20) **CMD** (exit 0)

```
python3 - [inline script, 19 lines]
./files/python -B submission/code/run.py conditional -j 4 > .tmp/conditional.log 2>&1; cat .tmp/conditional.log
```
→
```
conditional 0 (0.1, 1.0, 50) sec 0.79 {'ok': 320}
conditional 1 (0.1, 1.0, 100) sec 1.93 {'ok': 240}
conditional 2 (0.1, 1.0, 200) sec 7.17 {'ok': 160}
conditional 3 (0.1, 1.0, 400) sec 27.55 {'ok': 96}
conditional 4 (0.2, 2.0, 50) sec 0.71 {'ok': 320}
conditional 5 (0.2, 2.0, 100) sec 2.72 {'ok': 240}
conditional 6 (0.2, 2.0, 200) sec 8.57 {'ok': 160}
[… 2 lines omitted …]
conditional 9 (0.5, 1.0, 100) sec 1.97 {'ok': 240}
conditional 10 (0.5, 1.0, 200) sec 6.97 {'ok': 160}
conditional 11 (0.5, 1.0, 400) sec 24.37 {'ok': 96}
conditional 12 (0.1, 4.0, 50) sec 0.75 {'ok': 320}
conditional 13 (0.1, 4.0, 100) sec 1.96 {'ok': 240}
conditional 14 (0.1, 4.0, 200) sec 6.53 {'ok': 160}
conditional 15 (0.1, 4.0, 400) sec 34.15 {'ok': 96}
```

**2027-01-01T05:01:53Z** (+0:16:30) **MSG**

> I’ve written out the likelihood fluctuation bound, including the smoothed bit density, continuous measurement derivatives and circuit perturbation estimate. It gives \(O(\log(m+1)/\sqrt m)\) mean deviation after normalization about the finite-size mean. The proof treats convergence of that mean separately.

**2027-01-01T05:01:53Z** (+0:16:30) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 229 lines]
date; tail -3 .tmp/conditional.log; cat .tmp/high.log
```
→
```
Fri Jan  1 00:01:53 EST 2027
conditional 13 (0.1, 4.0, 100) sec 1.96 {'ok': 240}
conditional 14 (0.1, 4.0, 200) sec 6.53 {'ok': 160}
conditional 15 (0.1, 4.0, 400) sec 34.15 {'ok': 96}
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
```

**2027-01-01T05:02:00Z** (+0:16:37) **CMD** (exit 0)

```
python3 - [inline script, 5 lines]
date
```
→
```
[0.1, 1.0, 50] 3.54844 110.19698 0.17741 0.12905 -0.06159 0.71875 0.0 0.0
[0.1, 1.0, 100] 6.12458 65.17913 0.17356 0.11204 0.02887 0.39583 0.0 0.0
[0.1, 1.0, 200] 12.45935 941.33689 0.24349 0.10649 0.10389 0.30625 0.0 0.0
[0.1, 1.0, 400] 20.04868 750.45718 0.25343 0.09033 0.12462 0.19792 0.31579 0.0
[0.2, 2.0, 50] 4.92629 82.21839 0.43799 0.26923 0.12074 0.1375 0.0 0.0
[0.2, 2.0, 100] 9.0633 346.80822 0.43673 0.2699 0.14508 0.10833 0.97674 0.0
[0.2, 2.0, 200] 13.19386 380.88857 0.48292 0.22837 0.15284 0.0625 0.96429 0.0
[… 3 lines omitted …]
[0.5, 1.0, 200] 32.34764 1092.24876 1.19982 0.66182 0.03549 0.15 0.0 0.0
[0.5, 1.0, 400] 38.70102 2458.86185 0.96383 0.49992 0.03318 0.10417 0.75 0.0
[0.1, 4.0, 50] 3.24861 53.00198 0.22938 0.1671 0.18607 0.00313 0.0 0.0
[0.1, 4.0, 100] 5.57605 124.95965 0.27502 0.14342 0.17993 0.02917 0.0 0.0
[0.1, 4.0, 200] 8.86064 207.28834 0.25962 0.12324 0.19097 0.0375 0.0 0.0
[0.1, 4.0, 400] 13.20756 151.3721 0.2985 0.09878 0.21512 0.02083 0.93548 0.0
Fri Jan  1 00:02:00 EST 2027
```

**2027-01-01T05:02:42Z** (+0:17:19) **MSG**

> The conditional runs now cover 3,264 Haar completions. At \(m=400\), the fraction with a nonpositive alignment slope ranged from about 2% to 20% across the four points. That’s a warning against using the limiting slope as a finite-size acceptance test. The proof needs fixed slack and a size threshold.

**2027-01-01T05:02:42Z** (+0:17:19) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 99 lines]
date
```
→
```
Fri Jan  1 00:02:42 EST 2027
```

**2027-01-01T05:03:08Z** (+0:17:45) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 67 lines]
cat .tmp/high.log; wc -l submission/writeup.tex; date
```
→
```
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
671 submission/writeup.tex
Fri Jan  1 00:03:08 EST 2027
```

**2027-01-01T05:03:18Z** (+0:17:55) **CMD** (exit 0)

```
[wrote file .tmp/build.sh, 6 lines]
bash .tmp/build.sh > .tmp/confirm.log 2>&1; tail -14 .tmp/confirm.log; date
```
→
```
We will use
\[
 b^{-1}\|W\|^2\to1\text{ in each finite }L^s,\qquad
 b^{-2}\E\tr C_0^2\to0,\qquad \E(q_0-p)_+\to0 .
\]
Indeed, after ignoring the past outcomes the unread vector is Gaussian
conditional on $U$. Its mean squared norm divided by $b$ is a compressed
[… 31 lines omitted …]
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.out` (598 B)
note: Writing `.tmp/tex/writeup.toc` (215 B)
note: Writing `.tmp/tex/writeup.log` (9.54 KiB)
note: Writing `.tmp/tex/writeup.pdf` (121.87 KiB)
note: Writing `.tmp/tex/writeup.aux` (1.97 KiB)
Fri Jan  1 00:03:18 EST 2027
```

**2027-01-01T05:04:16Z** (+0:18:53) **MSG**

> The replacement for Appendix E builds locally. It separates the Gaussian comparison on unread modes from the signed calculation at measured bits, and states the list result as a restriction on selecting an unchanged candidate. The transition is statistical.

**2027-01-01T05:04:16Z** (+0:18:53) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 137 lines]
date
```
→
```
Fri Jan  1 00:04:16 EST 2027
```

**2027-01-01T05:04:57Z** (+0:19:34) **MSG**

> I’ve checked the random-matrix references against their published theorem statements. The norm argument uses Schultz’s result for three independent GOE matrices. I’m supplying the trace calculation and the passage to paired real quadratures explicitly, since the GOE norm theorem alone doesn’t give those steps.

**2027-01-01T05:04:58Z** (+0:19:35) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 114 lines]
date; cat .tmp/high.log
```
→
```
Fri Jan  1 00:04:58 EST 2027
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
```

**2027-01-01T05:05:25Z** (+0:20:02) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 63 lines]
date; cat .tmp/high.log; ps -eo pid,etime,%cpu,rss,args | grep '[r]un.py high' | cut -c -110
```
→
```
Fri Jan  1 00:05:25 EST 2027
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
    631       08:55  0.0  3492 /usr/bin/bash -c python3 - <<'PY' p='submission/code/optics.py' s=open(p).read(
    634       08:55  0.2 91352 ./files/python -B submission/code/run.py high -j 3
    638       08:55 92.1 64648 ./files/python -B submission/code/run.py high -j 3
    639       08:55 99.9 64748 ./files/python -B submission/code/run.py high -j 3
    640       08:55 92.1 65576 ./files/python -B submission/code/run.py high -j 3
```

**2027-01-01T05:06:01Z** (+0:20:38) **MSG**

> The inverse proof now uses a finite family of continuous profiles, followed by separate repairs for the two low-rank errors. This avoids inferring operator-norm convergence from empirical distributions. It also makes clear why the inverse bound can be chosen before the compression accuracy.

**2027-01-01T05:06:01Z** (+0:20:38) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 95 lines]
date; tail -2 .tmp/high.log
```
→
```
Fri Jan  1 00:06:01 EST 2027
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
```

**2027-01-01T05:06:28Z** (+0:21:05) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 64 lines]
date; tail .tmp/high.log
```
→
```
Fri Jan  1 00:06:28 EST 2027
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
```

**2027-01-01T05:07:17Z** (+0:21:54) **MSG**

> The proof now separates two uses of Haar randomness. The inverse and sparse compression bounds concern a fixed admissible pair of matrices. The clipped log determinant allows the block-diagonal multiplier to depend on the Haar draw. I’ve included a direct trace-series and covering argument for that stronger uniformity.

**2027-01-01T05:07:17Z** (+0:21:54) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 120 lines]
date; tail -2 .tmp/high.log
```
→
```
Fri Jan  1 00:07:17 EST 2027
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
```

**2027-01-01T05:07:46Z** (+0:22:23) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 82 lines]
date; tail .tmp/high.log
```
→
```
Fri Jan  1 00:07:46 EST 2027
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
```

**2027-01-01T05:08:22Z** (+0:22:59) **MSG**

> The conditional proof now treats both stages of the Haar completion. When the third image has already been fixed, its empirical and small-set bounds have to be imposed or checked. Only the rotation on the remaining complement is still Haar. I’ll make that condition explicit in the transfer handoff.

**2027-01-01T05:08:22Z** (+0:22:59) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 91 lines]
date; cat .tmp/high.log
```
→
```
Fri Jan  1 00:08:22 EST 2027
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
```

**2027-01-01T05:09:04Z** (+0:23:41) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 113 lines]
date; tail .tmp/high.log; bash .tmp/build.sh > .tmp/confirm.log 2>&1; cat .tmp/confirm.log | tail -20
```
→
```
Fri Jan  1 00:09:02 EST 2027
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.out` (1.24 KiB)
note: Writing `.tmp/tex/writeup.aux` (3.49 KiB)
note: Writing `.tmp/tex/writeup.toc` (502 B)
note: Writing `.tmp/tex/writeup.log` (9.61 KiB)
note: Writing `.tmp/tex/writeup.pdf` (206.91 KiB)
```

**2027-01-01T05:09:24Z** (+0:24:01) **MSG**

> Appendix G now builds with the other replacement text. I’ve proved the matching \(\varepsilon^2m\) exponent for the dark-coordinate example and spelled out how F10 transfers a conditional estimate to all sufficiently typical approximate roots of the observed circuit and mask. That transfer initially gives \(1-o(1)\) success. Amplification comes later.

**2027-01-01T05:09:24Z** (+0:24:01) **CMD** (exit 0)

```
date; tail .tmp/high.log; ps -eo pid,etime,%cpu,rss,args | grep '[r]un.py high' | cut -c -110; du -sh .
```
→
```
Fri Jan  1 00:09:24 EST 2027
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
    631       12:54  0.0  3492 /usr/bin/bash -c python3 - <<'PY' p='submission/code/optics.py' s=open(p).read(
    634       12:54  0.1 92932 ./files/python -B submission/code/run.py high -j 3
    638       12:54 94.6 64648 ./files/python -B submission/code/run.py high -j 3
    639       12:54 99.9 64748 ./files/python -B submission/code/run.py high -j 3
    640       12:54 94.6 65576 ./files/python -B submission/code/run.py high -j 3
97M	.
```

**2027-01-01T05:10:12Z** (+0:24:49) **CMD** (exit 0)

```
[wrote file submission/code/edge.py, 139 lines]
OPENBLAS_NUM_THREADS=1 ./files/python -B submission/code/edge.py | head -2; date
```
→
```
Fri Jan  1 00:10:11 EST 2027
(0.1, 4.0, 0.85, 100) {'top': np.float64(0.21323224327434054), 'edge': 0.2561128820438665, 'pred': 0.2998750520616412, 'gap': 0.043762170017774715, 'haar_alert': 0.0, 'trace': np.float64(0.023621203249282133), 'trace_tar …
(0.1, 4.0, 1.0, 100) {'top': np.float64(0.17621246268104515), 'edge': 0.23905636425904023, 'pred': 0.2998750520616411, 'gap': 0.060818687802600885, 'haar_alert': 0.0, 'trace': np.float64(0.01796214925413066), 'trace_targ …
Fri Jan  1 00:10:12 EST 2027
```

**2027-01-01T05:10:59Z** (+0:25:36) **MSG**

> I’ve started the spectral tests under three different laws. They cover fixed-weight Haar matrices, the coherent tilt in F4 and the exact full-readout spectral distribution. The tilted prefix runs also test the Schur complement used to rule out a second outlier.

**2027-01-01T05:10:59Z** (+0:25:36) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 119 lines]
date; tail -5 .tmp/edge.log; tail -3 .tmp/high.log
```
→
```
Fri Jan  1 00:10:59 EST 2027
edge 14 (0.5, 1.0, 1.0, 400) sec 9.1 {'ok': 400}
edge 15 (0.05, 12.0, 1.0, 100) sec 0.28 {'ok': 600}
edge 16 (0.05, 12.0, 1.0, 200) sec 0.61 {'ok': 500}
edge 17 (0.05, 12.0, 1.0, 400) sec 2.95 {'ok': 400}
edge 18 (0.1, 4.0, 1.0, 800) sec 3.55 {'ok': 100}
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
```

**2027-01-01T05:11:03Z** (+0:25:40) **CMD** (exit 0)

```
python3 - [inline script, 4 lines]
date
```
→
```
[0.1, 4.0, 0.85, 100] 0.25611 0.29988 0.22177 0.2937 0.19907 None None None 0.28753 0.01299
[0.1, 4.0, 0.85, 200] 0.25611 0.29988 0.23921 0.298 0.2269 None None None 0.32697 0.0
[0.1, 4.0, 0.85, 400] 0.25611 0.29988 0.24372 0.29718 0.23834 None None None 0.30727 0.0
[0.1, 4.0, 1.0, 100] 0.23906 0.29988 0.20915 0.29737 0.18618 0.28301 0.17785 0.32167 0.29783 None
[0.1, 4.0, 1.0, 200] 0.23906 0.29988 0.21585 0.29755 0.2051 0.29697 0.20515 0.418 0.28379 None
[0.1, 4.0, 1.0, 400] 0.23906 0.29988 0.2244 0.29806 0.2188 0.29728 0.22058 0.425 0.26213 None
[0.2, 2.0, 0.85, 100] 0.34097 0.35985 0.30444 0.35222 0.2771 None None None 0.45902 0.02667
[… 6 lines omitted …]
[0.5, 1.0, 1.0, 200] 0.61612 0.61728 0.59731 0.61556 0.57556 0.61519 0.57139 0.234 1.58196 None
[0.5, 1.0, 1.0, 400] 0.61612 0.61728 0.60215 0.6162 0.58833 0.61491 0.5889 0.1825 1.50124 None
[0.05, 12.0, 1.0, 100] 0.27652 0.40228 0.23898 0.40345 0.21322 0.35043 0.19831 0.31833 0.33773 None
[0.05, 12.0, 1.0, 200] 0.27652 0.40228 0.25085 0.3972 0.23558 0.38635 0.23751 0.422 0.30014 None
[0.05, 12.0, 1.0, 400] 0.27652 0.40228 0.25999 0.40342 0.25282 0.39313 0.25159 0.5275 0.31927 None
[0.1, 4.0, 1.0, 800] 0.23906 0.29988 0.23203 0.29927 0.2281 0.29843 0.22771 0.47 0.26097 None
Fri Jan  1 00:11:03 EST 2027
```

**2027-01-01T05:11:13Z** (+0:25:50) **CMD** (exit 0)

```
./files/python -B submission/code/run.py edge -j 4 > .tmp/edge.log 2>&1; cat .tmp/edge.log
```
→
```
edge 0 (0.1, 4.0, 0.85, 100) sec 0.3 {'ok': 600}
edge 1 (0.1, 4.0, 0.85, 200) sec 0.64 {'ok': 500}
edge 2 (0.1, 4.0, 0.85, 400) sec 2.99 {'ok': 400}
edge 3 (0.1, 4.0, 1.0, 100) sec 0.29 {'ok': 600}
edge 4 (0.1, 4.0, 1.0, 200) sec 0.51 {'ok': 500}
edge 5 (0.1, 4.0, 1.0, 400) sec 2.57 {'ok': 400}
edge 6 (0.2, 2.0, 0.85, 100) sec 0.32 {'ok': 600}
[… 6 lines omitted …]
edge 13 (0.5, 1.0, 1.0, 200) sec 1.75 {'ok': 500}
edge 14 (0.5, 1.0, 1.0, 400) sec 9.1 {'ok': 400}
edge 15 (0.05, 12.0, 1.0, 100) sec 0.28 {'ok': 600}
edge 16 (0.05, 12.0, 1.0, 200) sec 0.61 {'ok': 500}
edge 17 (0.05, 12.0, 1.0, 400) sec 2.95 {'ok': 400}
edge 18 (0.1, 4.0, 1.0, 800) sec 3.55 {'ok': 100}
edge 19 (0.1, 4.0, 1.0, 1600) sec 21.78 {'ok': 100}
```

**2027-01-01T05:11:34Z** (+0:26:11) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 83 lines]
date; tail -2 .tmp/edge.log; tail .tmp/high.log
```
→
```
Fri Jan  1 00:11:34 EST 2027
edge 18 (0.1, 4.0, 1.0, 800) sec 3.55 {'ok': 100}
edge 19 (0.1, 4.0, 1.0, 1600) sec 21.78 {'ok': 100}
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
```

**2027-01-01T05:12:17Z** (+0:26:54) **MSG**

> The edge tests are complete through \(m=400\), with an extra full-readout check through \(m=1600\). At \(\alpha=0.1,\nu=4,m=400\), the mean top squared singular value under the true law was \(0.2973\), close to the limiting \(0.2999\). Individual draws still varied substantially.

**2027-01-01T05:12:17Z** (+0:26:54) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 98 lines]
date; tail .tmp/high.log
```
→
```
Fri Jan  1 00:12:17 EST 2027
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
```

**2027-01-01T05:12:53Z** (+0:27:30) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 102 lines]
date; tail .tmp/high.log
```
→
```
Fri Jan  1 00:12:53 EST 2027
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
```

**2027-01-01T05:13:09Z** (+0:27:46) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 29 lines]
sed -i 's/The exponential moments of the geometries/The exponential moments of the geometric variables/' submission/writeup.tex
bash .tmp/build.sh > .tmp/confirm.log 2>&1; tail -16 .tmp/confirm.log; date; tail .tmp/high.log
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.pdf` (246.58 KiB)
note: Writing `.tmp/tex/writeup.out` (1.69 KiB)
note: Writing `.tmp/tex/writeup.toc` (694 B)
note: Writing `.tmp/tex/writeup.log` (9.64 KiB)
note: Writing `.tmp/tex/writeup.aux` (4.14 KiB)
Fri Jan  1 00:13:09 EST 2027
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
```

**2027-01-01T05:13:12Z** (+0:27:49) **CMD** (exit 0)

```
python3 - [inline script, 24 lines]
[wrote file submission/code/high.py, 10 lines]
./files/python -B submission/code/run.py high -j 3 > .tmp/high.log 2>&1; cat .tmp/high.log
```
→
```
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
high 1 (0.02, 0.8, 400, 1.0, 0.0, 18) sec 949.26 {'ok': 1165, 'cap': 35}
```

**2027-01-01T05:13:14Z** (+0:27:51) **MSG**

> Appendix H now includes the full tilted-law proof, the transfer back to the optical experiment and the finite full-readout identity. I also kept the example where a coefficient logarithm diverges. The spectral proof uses capped traces there, with the stronger concentration rate needed to survive the tilt.

**2027-01-01T05:14:36Z** (+0:29:13) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
[appended to file NOTES.md, 4 lines]
date; tail .tmp/haar.log
```
First lines of `NOTES.md` (4 lines):
```
## 00:14 EST
Local offline build E,G,H succeeds. The exterior literature checked consists of Meckes–Meckes arXiv:1210.2681v3 Cor. 17 for 12 in the unitary concentration exponent, Schultz math/0308192 Thm A for three GOE norms and Col
Independent exact checks in code/identities.py pass. Conditional, edge, truth and high runs completed. Number of trials missing on 192-bit rerun of 400-site full masks at alpha .02 nu .8 is 35/1200 due to the click cap, 
```
→
```
Fri Jan  1 00:14:36 EST 2027
haar 0 ('haar', 50) sec 0.27 {'ok': 320}
haar 1 ('haar', 100) sec 0.99 {'ok': 260}
haar 2 ('haar', 200) sec 4.01 {'ok': 180}
```

**2027-01-01T05:15:00Z** (+0:29:37) **MSG**

> The higher-precision rerun recovered most of the excluded \(m=400\) full-mask draws. It retained 1,165 of 1,200, with 35 still above the click cap. I’ll use a separate photon-number calculation to test the pilot without that subset-sum precision issue.

**2027-01-01T05:15:00Z** (+0:29:37) **CMD** (exit 0)

```
date; tail -4 .tmp/haar.log; cat .tmp/high.log; df -h . | tail -1
```
→
```
Fri Jan  1 00:15:00 EST 2027
haar 3 ('haar', 400) sec 19.15 {'ok': 128}
haar 4 ('spike', 50) sec 0.25 {'ok': 320}
haar 5 ('spike', 100) sec 0.91 {'ok': 260}
haar 6 ('spike', 200) sec 3.7 {'ok': 180}
high 0 (0.02, 0.8, 200, 1.0, 0.0, 18) sec 52.53 {'ok': 1199, 'cap': 1}
high 1 (0.02, 0.8, 400, 1.0, 0.0, 18) sec 949.26 {'ok': 1165, 'cap': 35}
<host>:   20T   11T  9.1T  55%
```

**2027-01-01T05:15:26Z** (+0:30:03) **CMD** (exit 0)

```
[wrote file submission/code/haar.py, 198 lines]
./files/python -B submission/code/run.py haar -j 5 > .tmp/haar.log 2>&1; tail -20 .tmp/haar.log
```
→
```
haar 4 ('spike', 50) sec 0.25 {'ok': 320}
haar 5 ('spike', 100) sec 0.91 {'ok': 260}
haar 6 ('spike', 200) sec 3.7 {'ok': 180}
haar 7 ('spike', 400) sec 19.28 {'ok': 128}
haar 8 ('initial', 50) sec 0.24 {'ok': 320}
haar 9 ('initial', 100) sec 0.77 {'ok': 260}
haar 10 ('initial', 200) sec 2.55 {'ok': 180}
[… 6 lines omitted …]
haar 17 ('closed', 100) sec 0.17 {'ok': 260}
haar 18 ('closed', 200) sec 0.4 {'ok': 180}
haar 19 ('closed', 400) sec 1.46 {'ok': 128}
haar 20 ('positive', 50) sec 0.08 {'ok': 320}
haar 21 ('positive', 100) sec 0.13 {'ok': 260}
haar 22 ('positive', 200) sec 0.29 {'ok': 180}
haar 23 ('positive', 400) sec 1.04 {'ok': 128}
```

**2027-01-01T05:15:30Z** (+0:30:07) **CMD** (exit 0)

```
[wrote file submission/code/deletion.cpp, 112 lines]
g++ -O3 -std=c++17 -fPIC -shared submission/code/deletion.cpp -o .tmp/deletion.so; date; tail -5 .tmp/haar.log
```
→
```
Fri Jan  1 00:15:30 EST 2027
haar 19 ('closed', 400) sec 1.46 {'ok': 128}
haar 20 ('positive', 50) sec 0.08 {'ok': 320}
haar 21 ('positive', 100) sec 0.13 {'ok': 260}
haar 22 ('positive', 200) sec 0.29 {'ok': 180}
haar 23 ('positive', 400) sec 1.04 {'ok': 128}
```

**2027-01-01T05:15:42Z** (+0:30:19) **CMD** (exit 0)

```
date; python3 - [inline script, 6 lines]
```
→
```
Fri Jan  1 00:15:42 EST 2027
['haar', 50] {'inv': 40.2187, 'first_scale': 3.188, 'max_scale': 12.1207, 'clip_adaptive': -0.0938, 'odd_scale': 0.0964}
['haar', 400] {'inv': 14.1149, 'first_scale': 1.8691, 'max_scale': 2.4924, 'clip_adaptive': -0.0314, 'odd_scale': 0.0772}
['spike', 50] {'inv': 13.7458, 'first_scale': 2.6345, 'max_scale': 4.8941, 'clip_adaptive': -0.093, 'odd_scale': 0.0404}
['spike', 400] {'inv': 14.7915, 'first_scale': 1.9392, 'max_scale': 2.6503, 'clip_adaptive': -0.0317, 'odd_scale': 0.0162}
['initial', 50] {'Z': 0.078, 'K': 0.0775, 'covariance_scale': 3.862, 'phase_quantile': 0.0396, 'GOE_quantile': 0.0365}
['initial', 400] {'Z': 0.0775, 'K': 0.0775, 'covariance_scale': 3.6153, 'phase_quantile': 0.0072, 'GOE_quantile': 0.0067}
['mixed_initial', 50] {'Z': 0.1246, 'K': 0.1233, 'covariance_scale': 3.7166}
['mixed_initial', 400] {'Z': 0.1234, 'K': 0.1233, 'covariance_scale': 3.6899}
['closed', 50] {'Z': 0.0809, 'K': 0.0792, 'covariance_scale': 2.3503}
['closed', 400] {'Z': 0.0794, 'K': 0.0792, 'covariance_scale': 2.3979}
['positive', 50] {'cross': 0.0273, 'energy2': 0.0525, 'var2': 0.0526, 'sigma_err': 0.0188, 'projection_err': 0.0728}
['positive', 400] {'cross': 0.0094, 'energy2': 0.0525, 'var2': 0.0526, 'sigma_err': 0.0061, 'projection_err': 0.0252}
```

**2027-01-01T05:16:20Z** (+0:30:57) **MSG**

> The interlaced noisy-query test shows the two residual blocks becoming closer to orthogonal. Their largest cross entry averaged \(0.0273\) at \(m=50\) and \(0.0094\) at \(m=400\). The proof still has to justify continuation from that positive probability model to the physical bit law.

**2027-01-01T05:16:25Z** (+0:31:02) **CMD** (exit 0)

```
[wrote file submission/code/photon.py, 127 lines]
OPENBLAS_NUM_THREADS=1 ./files/python -B submission/code/photon.py | tee submission/code/photon_checks.txt; date
```
→
```
1 n=2 both in 0:5 measured 0.461250 ref 0.464425 abs_z 0.986
2 n=2 both in 0:5 measured 0.584833 ref 0.585456 abs_z 0.196
3 n=2 both in 0:5 measured 0.249833 ref 0.251483 abs_z 0.589
4 n=2 both in 0:5 measured 0.369208 ref 0.363851 abs_z 1.725
5 n=2 both in 0:5 measured 0.238917 ref 0.235788 abs_z 1.142
6 n=2 both in 0:5 measured 0.309167 ref 0.304916 abs_z 1.431
8 n=2 both in 0:5 measured 0.223417 ref 0.227702 abs_z 1.583
normalization for n=4,6,8,10,12 ok
Fri Jan  1 00:16:25 EST 2027
```

**2027-01-01T05:17:25Z** (+0:32:02) **MSG**

> The independent photon sampler passed checks against the exact two-photon law and normalization through 12 photons. It’s now running the pilot and damped solver on true records. For the polynomial iterations, I also found a way to retain an \(m^{-1/2}\) moment rate through the continuation argument when the deterministic parameters converge at least that fast.

**2027-01-01T05:17:25Z** (+0:32:02) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 107 lines]
date; tail -5 .tmp/photon.log
```
→
```
Fri Jan  1 00:17:25 EST 2027
photon 0 (0.01, 10.0, 100) sec 2.65 {'ok': 1200}
photon 1 (0.01, 10.0, 200) sec 7.54 {'ok': 1200}
photon 2 (0.01, 10.0, 300) sec 14.0 {'ok': 1200}
```

**2027-01-01T05:17:49Z** (+0:32:26) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 72 lines]
date; tail .tmp/photon.log
```
→
```
Fri Jan  1 00:17:49 EST 2027
photon 0 (0.01, 10.0, 100) sec 2.65 {'ok': 1200}
photon 1 (0.01, 10.0, 200) sec 7.54 {'ok': 1200}
photon 2 (0.01, 10.0, 300) sec 14.0 {'ok': 1200}
```

**2027-01-01T05:18:28Z** (+0:33:05) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 118 lines]
date; tail .tmp/photon.log
```
→
```
Fri Jan  1 00:18:28 EST 2027
photon 0 (0.01, 10.0, 100) sec 2.65 {'ok': 1200}
photon 1 (0.01, 10.0, 200) sec 7.54 {'ok': 1200}
photon 2 (0.01, 10.0, 300) sec 14.0 {'ok': 1200}
photon 3 (0.01, 10.0, 400) sec 74.52 {'ok': 1200}
photon 4 (0.02, 0.8, 50) sec 1.93 {'ok': 1500}
photon 5 (0.02, 0.8, 100) sec 3.37 {'ok': 1500}
photon 6 (0.02, 0.8, 200) sec 7.26 {'ok': 1500}
```

**2027-01-01T05:18:35Z** (+0:33:12) **MSG**

> The F3 write-up now covers both query directions, shared histories and interpolation of even moments. The direct photon experiment has also completed all 4,800 draws at \(\alpha=0.01,\nu=10\) across four sizes without exclusions. I’ll compare those outcomes with the finite-size pilot predictions.

**2027-01-01T05:18:35Z** (+0:33:12) **CMD** (exit 0)

```
date; python3 - [inline script, 5 lines]
wc -l submission/writeup.tex
```
→
```
Fri Jan  1 00:18:35 EST 2027
[0.01, 10.0, 100] {'ok': 1200} 10.00667 -0.00371 0.08915 0.09447 0.11994 0.02826 0.02883 1.0 0.5 1.18388
[0.01, 10.0, 200] {'ok': 1200} 19.50333 -0.02926 0.08915 0.09314 0.16204 0.03632 0.03682 1.0 0.875 3.54877
[0.01, 10.0, 300] {'ok': 1200} 29.175 0.02274 0.08915 0.08959 0.16792 0.0371 0.0387 0.95833 0.8125 4.40505
[0.01, 10.0, 400] {'ok': 1200} 40.165 0.06837 0.08915 0.09385 0.17037 0.03645 0.04037 0.97917 0.97917 6.43279
[0.02, 0.8, 50] {'ok': 1500} 0.75067 0.00128 0.01032 0.03404 0.07677 0.03976 0.03393 1.0 0.29167 1.23246
[0.02, 0.8, 100] {'ok': 1500} 1.504 0.01049 0.01032 0.0242 0.07096 0.02376 0.03695 1.0 0.35417 1.23246
[0.02, 0.8, 200] {'ok': 1500} 3.08133 -0.00029 0.01032 0.01863 0.06635 0.01434 0.03791 0.97917 0.4375 3.41004
2278 submission/writeup.tex
```

**2027-01-01T05:18:44Z** (+0:33:21) **CMD** (exit 0)

```
OPENBLAS_NUM_THREADS=1 PYTHONPATH=submission/code ./files/python -B - [inline script, 15 lines]
date
```
→
```
start 0.08371018074787945 (0.08915600378273966, 0.7965113724379761) (0.09024043569155882, 0.9196766060747891)
0 0.08371018074787945 0.0881256284428995 [ 1.34504378 -0.74026904 -0.00305442]
1 0.0881256284428995 0.08892752524909375 [ 1.21740658 -0.78612201 -0.0021782 ]
2 0.08892752524909375 0.08910273999942775 [ 1.19082224 -0.79757829 -0.00198608]
3 0.08910273999942775 0.08914342681580811 [ 1.18472451 -0.80031932 -0.00194144]
4 0.08914342681580811 0.08915302483773346 [ 1.18329031 -0.80097045 -0.00193091]
5 0.08915302483773346 0.08915529767848618 [ 1.18295092 -0.8011249  -0.00192841]
[… 23 lines omitted …]
raw_res {'n': 1200, 'mean': 0.17037, 'se': 0.00421, 'min': 0.0, 'median': 0.12202, 'p90': 0.3776, 'p99': 0.67531, 'max': 0.80938}
root_energy {'n': 48, 'mean': 0.09595, 'se': 0.00999, 'min': 0.01534, 'median': 0.07354, 'p90': 0.20965, 'p99': 0.28629, 'max': 0.30084}
root_shift {'n': 48, 'mean': 0.07664, 'se': 0.00574, 'min': 0.01849, 'median': 0.06788, 'p90': 0.12437, 'p99': 0.20056, 'max': 0.20597}
onemove {'n': 1200, 'mean': 0.02785, 'se': 0.00076, 'min': 0.00316, 'median': 0.01892, 'p90': 0.05051, 'p99': 0.15038, 'max': 0.20934}
mark5 {'n': 1200, 'mean': 0.59256, 'se': 0.00744, 'min': 0.1158, 'median': 0.59939, 'p90': 0.92521, 'p99': 1.0, 'max': 1.0}
mark_target5 {'n': 1200, 'mean': 0.47575, 'se': 0.0, 'min': 0.47575, 'median': 0.47575, 'p90': 0.47575, 'p99': 0.47575, 'max': 0.47575}
Fri Jan  1 00:18:44 EST 2027
```

**2027-01-01T05:19:25Z** (+0:34:02) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 101 lines]
date; tail -5 .tmp/photon.log
```
→
```
Fri Jan  1 00:19:25 EST 2027
photon 5 (0.02, 0.8, 100) sec 3.37 {'ok': 1500}
photon 6 (0.02, 0.8, 200) sec 7.26 {'ok': 1500}
photon 7 (0.02, 0.8, 400) sec 54.44 {'ok': 1500}
photon 8 (0.02, 4.0, 50) sec 1.63 {'ok': 1000}
photon 9 (0.02, 4.0, 100) sec 3.54 {'ok': 1000}
```

**2027-01-01T05:19:36Z** (+0:34:13) **CMD** (exit 0)

```
./files/python -B submission/code/run.py photon -j 6 > .tmp/photon.log 2>&1; tail -20 .tmp/photon.log
```
→
```
photon 0 (0.01, 10.0, 100) sec 2.65 {'ok': 1200}
photon 1 (0.01, 10.0, 200) sec 7.54 {'ok': 1200}
photon 2 (0.01, 10.0, 300) sec 14.0 {'ok': 1200}
photon 3 (0.01, 10.0, 400) sec 74.52 {'ok': 1200}
photon 4 (0.02, 0.8, 50) sec 1.93 {'ok': 1500}
photon 5 (0.02, 0.8, 100) sec 3.37 {'ok': 1500}
photon 6 (0.02, 0.8, 200) sec 7.26 {'ok': 1500}
photon 7 (0.02, 0.8, 400) sec 54.44 {'ok': 1500}
photon 8 (0.02, 4.0, 50) sec 1.63 {'ok': 1000}
photon 9 (0.02, 4.0, 100) sec 3.54 {'ok': 1000}
photon 10 (0.02, 4.0, 150) sec 5.53 {'ok': 1000}
photon 11 (0.02, 4.0, 200) sec 8.99 {'ok': 1000}
```

**2027-01-01T05:19:49Z** (+0:34:26) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 63 lines]
date; tail -4 .tmp/photon.log
```
→
```
Fri Jan  1 00:19:49 EST 2027
photon 8 (0.02, 4.0, 50) sec 1.63 {'ok': 1000}
photon 9 (0.02, 4.0, 100) sec 3.54 {'ok': 1000}
photon 10 (0.02, 4.0, 150) sec 5.53 {'ok': 1000}
photon 11 (0.02, 4.0, 200) sec 8.99 {'ok': 1000}
```

**2027-01-01T05:20:27Z** (+0:35:04) **MSG**

> The direct photon runs finished with 14,800 records and no exclusions. They show why the pilot theorem needs its order of limits. At \(m=400,\alpha=0.01,\nu=10\), the average field energy was close to its prediction, but the residual still varied widely. I’ll report those separately from the geometric convergence of the limiting scalar iteration.

**2027-01-01T05:20:27Z** (+0:35:04) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 95 lines]
date
```
→
```
Fri Jan  1 00:20:27 EST 2027
```

**2027-01-01T05:20:59Z** (+0:35:36) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 94 lines]
date
```
→
```
Fri Jan  1 00:20:59 EST 2027
```

**2027-01-01T05:21:37Z** (+0:36:14) **MSG**

> The pilot proof now gives a quantitative bound after the large-\(m\) limit. Its mean squared residual is bounded by \(C(1-f+\theta^j)\) for \(f\) near one and \(\theta<1\). This separates the error from omitted sites from the error due to finite update depth.

**2027-01-01T05:21:37Z** (+0:36:14) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 104 lines]
date
```
→
```
Fri Jan  1 00:21:37 EST 2027
```

**2027-01-01T05:22:06Z** (+0:36:43) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 75 lines]
sed -i 's/This precision assertion is internal: using/This is an internal precision assertion. Using/' submission/writeup.tex
bash .tmp/build.sh > .tmp/confirm.log 2>&1; tail -16 .tmp/confirm.log; date
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.pdf` (318.33 KiB)
note: Writing `.tmp/tex/writeup.out` (2.40 KiB)
note: Writing `.tmp/tex/writeup.aux` (5.68 KiB)
note: Writing `.tmp/tex/writeup.toc` (1.02 KiB)
note: Writing `.tmp/tex/writeup.log` (9.70 KiB)
Fri Jan  1 00:22:06 EST 2027
```

**2027-01-01T05:22:13Z** (+0:36:50) **MSG**

> Appendix I now builds. I strengthened the amplification step using S1 on an exponential of Hamming distance. For fixed fitting tolerances, it gives conditional failure at most \(C e^{-c\sqrt m}\) outside a Haar set of size \(C e^{-cm}\), with an existential size threshold. I’ll check the same neighborhood argument for count alignment.

**2027-01-01T05:22:49Z** (+0:37:26) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 85 lines]
date
```
→
```
Fri Jan  1 00:22:49 EST 2027
```

**2027-01-01T05:23:16Z** (+0:37:53) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 69 lines]
date
```
→
```
Fri Jan  1 00:23:16 EST 2027
```

**2027-01-01T05:23:55Z** (+0:38:32) **MSG**

> I’ve checked the finite-cutoff recentering and the central count inequalities. One qualification matters for the next step. The three matched directions exist with positive limiting lengths at sufficiently typical roots. The zero field is also a root, and its directions cannot be normalized.

**2027-01-01T05:23:56Z** (+0:38:33) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 103 lines]
date
```
→
```
Fri Jan  1 00:23:56 EST 2027
```

**2027-01-01T05:24:27Z** (+0:39:04) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 80 lines]
date
```
→
```
Fri Jan  1 00:24:27 EST 2027
```

**2027-01-01T05:25:05Z** (+0:39:42) **MSG**

> The count-response calculation checks out algebraically. In the limiting matched system, the Schur complement is \(-G-2r_0\), and the alignment derivative is strictly positive. The next step is to justify that same sign on the actual local solution branch, where an inverse-norm bound alone would only control magnitude.

**2027-01-01T05:25:05Z** (+0:39:42) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 103 lines]
date
```
→
```
Fri Jan  1 00:25:05 EST 2027
```

**2027-01-01T05:25:30Z** (+0:40:07) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 60 lines]
bash .tmp/build.sh > .tmp/confirm.log 2>&1; tail -25 .tmp/confirm.log; tail -4 .tmp/tex/out.txt; date; wc -w -c submission/writeup.tex
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: writeup.tex:2822: Overfull \hbox (12.65071pt too wide) detected at line 2822
warning: writeup.tex:2928: Overfull \hbox (6.27722pt too wide) detected at line 2928
note: Rerunning TeX because "writeup.toc" changed ...
warning: writeup.tex:2822: Overfull \hbox (12.65071pt too wide) detected at line 2822
warning: writeup.tex:2928: Overfull \hbox (6.27722pt too wide) detected at line 2928
[… 3 lines omitted …]
note: Writing `.tmp/tex/writeup.out` (2.86 KiB)
note: Writing `.tmp/tex/writeup.aux` (6.99 KiB)
note: Writing `.tmp/tex/writeup.pdf` (363.88 KiB)
note: Writing `.tmp/tex/writeup.toc` (1.21 KiB)
                                                 48
Fri Jan  1 00:25:30 EST 2027
 24496 175655 submission/writeup.tex
```

**2027-01-01T05:25:33Z** (+0:40:10) **CMD** (exit 0)

```
nl -ba submission/writeup.tex | sed -n '2810,2833p;2914,2937p'; cat .tmp/tex/writeup.toc; date
```
→
```
  2810	\clearpage
  2811	% BEGIN app_weight_first.tex
  2812	\section{Centered packets and the count window}\label{app:weights}\label{sec:weight}
  2813	Continue at a strictly informative point with the scalars of F8.
  2814	Use unscaled field $A=w/\sqrt d$ and trial tilt $0<v<1$.
  2815	Put $t_v=1-v$, $u_v=v/t_v$, $\mathsf K=\lambda RR^T$ and
  2816	$\mathcal K b=\mathsf K\bar b$. In this section
[… 48 lines omitted …]
\contentsline {section}{\numberline {I}A data-only pilot}{30}{appendix.I}%
\contentsline {subsection}{\numberline {I.1}Probability spaces and limit order}{30}{subsection.I.1}%
\contentsline {subsection}{\numberline {I.2}Joint polynomial regression}{30}{subsection.I.2}%
\contentsline {subsection}{\numberline {I.3}Two scalar updates}{34}{subsection.I.3}%
\contentsline {section}{\numberline {J}Centered packets and the count window}{42}{appendix.J}%
\contentsline {subsection}{\numberline {J.1}Three matched modes and response}{44}{subsection.J.1}%
Fri Jan  1 00:25:33 EST 2027
```

**2027-01-01T05:25:48Z** (+0:40:25) **CMD** (exit 0)

```
python3 - [inline script, 21 lines]
bash .tmp/build.sh > .tmp/confirm.log 2>&1; tail -20 .tmp/confirm.log; date
```
→
```
175698 24496 3310
note: using only cached resource files
note: Running TeX ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.toc` (1.21 KiB)
note: Writing `.tmp/tex/writeup.out` (2.86 KiB)
note: Writing `.tmp/tex/writeup.log` (9.74 KiB)
note: Writing `.tmp/tex/writeup.pdf` (363.89 KiB)
note: Writing `.tmp/tex/writeup.aux` (6.99 KiB)
Fri Jan  1 00:25:48 EST 2027
```

**2027-01-01T05:28:02Z** (+0:42:39) **MSG**

> The first replacement draft now covers E, G, H, I and J through F14. I’ll check it against the source labels and downstream uses, then extend the inverse tests to larger matrices. At the sizes tested so far, some count derivatives still have the wrong sign even though the limiting formula is positive.

**2027-01-01T05:28:08Z** (+0:42:45) **CMD** (exit 1)

```
head -80 submission/code/optics.py; OPENBLAS_NUM_THREADS=1 ./files/python -B submission/code/theory.py; cat .tmp/conditional.log; cat /sys/fs/cgroup/{cpu.max,memory.max} 2>/dev/null
```
→
```
"""Finite true-experiment diagnostics. Exponential in the click count.
All real pairs in this module use interlaced entries sqrt(2) Re, sqrt(2) Im.
"""
import ctypes as ct
from pathlib import Path
import numpy as np
from numpy.linalg import slogdet,inv
[… 92 lines omitted …]
conditional 9 (0.5, 1.0, 100) sec 1.97 {'ok': 240}
conditional 10 (0.5, 1.0, 200) sec 6.97 {'ok': 160}
conditional 11 (0.5, 1.0, 400) sec 24.37 {'ok': 96}
conditional 12 (0.1, 4.0, 50) sec 0.75 {'ok': 320}
conditional 13 (0.1, 4.0, 100) sec 1.96 {'ok': 240}
conditional 14 (0.1, 4.0, 200) sec 6.53 {'ok': 160}
conditional 15 (0.1, 4.0, 400) sec 34.15 {'ok': 96}
```

**2027-01-01T05:29:13Z** (+0:43:50) **CMD** (exit 0)

```
[wrote file submission/code/large.py, 118 lines]
export OPENBLAS_NUM_THREADS=1
./files/python -B submission/code/run.py large -j 2 -n 4 --suffix _check
```
→
```
large 0 (0.1, 1.0, 400) sec 0.31 {'ok': 4}
large 1 (0.1, 1.0, 800) sec 0.04 {'ok': 4}
large 2 (0.1, 1.0, 1600) sec 0.25 {'ok': 4}
large 3 (0.1, 1.0, 3200) sec 1.5 {'ok': 4}
large 4 (0.1, 1.0, 6400) sec 9.23 {'ok': 4}
large 5 (0.1, 4.0, 400) sec 0.33 {'ok': 4}
large 6 (0.1, 4.0, 800) sec 0.06 {'ok': 4}
large 7 (0.1, 4.0, 1600) sec 0.24 {'ok': 4}
large 8 (0.1, 4.0, 3200) sec 1.5 {'ok': 4}
large 9 (0.1, 4.0, 6400) sec 9.16 {'ok': 4}
large 10 (0.2, 2.0, 400) sec 0.32 {'ok': 4}
large 11 (0.2, 2.0, 800) sec 0.11 {'ok': 4}
large 12 (0.2, 2.0, 1600) sec 0.74 {'ok': 4}
large 13 (0.2, 2.0, 3200) sec 4.75 {'ok': 4}
```

**2027-01-01T05:29:43Z** (+0:44:20) **MSG**

> I checked the likelihood argument through the boundary of the measurement triangle. The surface is convex in the measurement fractions. Strict negative curvature holds locally in the scalar variable at an interior optimum, and it vanishes at the transition. The draft now separates these claims and states which fluctuation bound is about the finite-size mean.

**2027-01-01T05:31:41Z** (+0:46:18) **MSG**

> The first review’s dark-site counterexample still rules out a failure exponent independent of the requested accuracy. I obtained upper and lower bounds with exponent proportional to \(\varepsilon^2m\) at fixed small \(\varepsilon\). I also found a way to bound the deterministic error of the likelihood surface by averaging the one-site estimates across the measurement grid. I’ll check that argument separately before including it.

**2027-01-01T05:34:08Z** (+0:48:45) **CMD** (exit 0)

```
[wrote file .tmp/finite.tex, 250 lines]
./files/python -B - [inline script, 14 lines]
bash .tmp/build.sh >.tmp/new.log 2>&1; tail -30 .tmp/new.log
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.log` (9.76 KiB)
note: Writing `.tmp/tex/writeup.out` (3.08 KiB)
note: Writing `.tmp/tex/writeup.aux` (7.51 KiB)
note: Writing `.tmp/tex/writeup.pdf` (387.18 KiB)
note: Writing `.tmp/tex/writeup.toc` (1.31 KiB)
```

**2027-01-01T05:34:12Z** (+0:48:49) **CMD** (exit 0)

```
date; tail -8 .tmp/large.log; grep -n 'G.*standard circular vector' submission/writeup.tex; cat .tmp/tex/writeup.toc; wc -l progress.md
```
→
```
Fri Jan  1 00:34:11 EST 2027
large 0 (0.1, 1.0, 400) sec 1.38 {'ok': 1024}
large 1 (0.1, 1.0, 800) sec 3.33 {'ok': 800}
large 2 (0.1, 1.0, 1600) sec 16.06 {'ok': 576}
large 3 (0.1, 1.0, 3200) sec 69.69 {'ok': 384}
740:$G$ a standard circular vector in $\C^b$, has circular
[… 8 lines omitted …]
\contentsline {section}{\numberline {I}A data-only pilot}{34}{appendix.I}%
\contentsline {subsection}{\numberline {I.1}Probability spaces and limit order}{34}{subsection.I.1}%
\contentsline {subsection}{\numberline {I.2}Joint polynomial regression}{34}{subsection.I.2}%
\contentsline {subsection}{\numberline {I.3}Two scalar updates}{38}{subsection.I.3}%
\contentsline {section}{\numberline {J}Centered packets and the count window}{46}{appendix.J}%
\contentsline {subsection}{\numberline {J.1}Three matched modes and response}{48}{subsection.J.1}%
2 progress.md
[1 line(s) removed]
```

**2027-01-01T05:34:31Z** (+0:49:08) **MSG**

> The new finite-grid proof gives an \(O(m^{-1/8}\log^3(em))\) bound on mean absolute error per mode, uniformly over prescribed measurement counts. It uses a Fourier bound for one unread Husimi coordinate and cancellation between two conditional replicas. I’ve kept it separate from the original qualitative proof so the fitted-field argument can be checked independently.

**2027-01-01T05:34:32Z** (+0:49:09) **CMD** (exit 0)

```
date; sed -n '74,210p' submission/code/optics.py; cat submission/code/truth.py; cat submission/code/subsets.cpp; tail -6 .tmp/large.log; ls -la .tmp/cache/Tectonic
```
→
```
Fri Jan  1 00:34:32 EST 2027
        F=self.F=realify(U)
        self.D=np.tile(np.array([pt.lam/(1-pt.lam),-pt.lam/(1+pt.lam)]),k)
        # Unconditional Husimi draw on final sites via a real covariance square root.
        g=rng.normal(size=2*m)
        x=g+F@((np.sqrt(1+self.D)-1)*(F.T@g))
        self.xh=x[2*(m-het):]
[… 356 lines omitted …]
drwxr-xr-x   3 3 Dec 31 23:48 ..
drwxr-xr-x 252 252 Dec 31 23:48 files
drwxr-xr-x   2 3 Dec 31 23:48 formats
drwxr-xr-x   2 3 Dec 31 23:48 indexes
drwxr-xr-x   2 3 Dec 31 23:48 manifests
drwxr-xr-x   2 3 Dec 31 23:48 redirects
drwxr-xr-x   2 3 Dec 31 23:48 urls
```

**2027-01-01T05:35:59Z** (+0:50:36) **MSG**

> I’m testing the Fourier estimate below, on and above the transition. On 144 small instances, the independent inclusion–exclusion calculation agreed with the new evaluator to within \(6\times10^{-15}\). The larger inverse tests have also reached 6,400 modes. These are numerical checks, separate from the proofs.

**2027-01-01T05:35:59Z** (+0:50:36) **CMD** (exit 0)

```
python3 - [inline script, 20 lines]
[appended to file progress.md, 1 lines]
date; tail .tmp/fourier.log
```
→
```
Fri Jan  1 00:35:59 EST 2027
fourier 0 (0.1, 1.0, 80, 0.2, 0.3) sec 3.45 {'ok': 1000}
fourier 1 (0.1, 1.0, 160, 0.2, 0.3) sec 5.98 {'ok': 800}
```

**2027-01-01T05:37:32Z** (+0:52:09) **CMD** (exit 0)

```
[wrote file .tmp/edit.py, 125 lines]
./files/python -B .tmp/edit.py
[wrote file submission/code/export.py, 41 lines]
./files/python -B submission/code/export.py --integrate
[wrote file .tmp/paper.sh, 5 lines]
bash .tmp/paper.sh > .tmp/paper.log 2>&1; tail -15 .tmp/paper.log; date
```
→
```
  File ".tmp/edit.py", line 20
    edit(r'Both signs of the empirical mixed field converge to the
         ^
SyntaxError: unterminated string literal (detected at line 20)
app_info.tex retains 11 additional ['eq:w5bias', 'eq:w5char', 'eq:w5dens', 'eq:w5fluct', 'eq:w5haar', 'eq:w5project', 'eq:w5speed', 'prop:w5bias', 'sec:w5finite']
app_inverse.tex retains 14 additional ['eq:w5input']
app_edge.tex retains 5 additional []
[… 11 lines omitted …]
note: Writing `main.bbl` (47.65 KiB)
note: Writing `main.out` (21.17 KiB)
note: Writing `main.log` (20.46 KiB)
note: Writing `main.aux` (52.98 KiB)
note: Writing `main.pdf` (909.16 KiB)
note: Writing `mainNotes.bib` (104 B)
Fri Jan  1 00:37:32 EST 2027
```

**2027-01-01T05:37:35Z** (+0:52:12) **CMD** (exit 0)

```
python3 - [inline script, 7 lines]
./files/python -B .tmp/edit.py; tail -7 .tmp/paper.log; grep -E '(Overfull|Citation|undefined)' .tmp/proof-paper/main.log | head -10; cat .tmp/fourier.log | tail -3
```
→
```
note: Writing `main.blg` (934 B)
note: Writing `main.bbl` (47.65 KiB)
note: Writing `main.out` (21.17 KiB)
note: Writing `main.log` (20.46 KiB)
note: Writing `main.aux` (52.98 KiB)
note: Writing `main.pdf` (909.16 KiB)
note: Writing `mainNotes.bib` (104 B)
fourier 0 (0.1, 1.0, 80, 0.2, 0.3) sec 3.45 {'ok': 1000}
fourier 1 (0.1, 1.0, 160, 0.2, 0.3) sec 5.98 {'ok': 800}
fourier 2 (0.1, 1.0, 240, 0.2, 0.3) sec 14.12 {'ok': 600}
```

**2027-01-01T05:37:44Z** (+0:52:21) **MSG**

> I found a stronger counterexample to the unqualified frame statement. A nonzero regular root can have two of the three required lists vanish, even at the prescribed central tilt. The typicality condition used later rules this out. I’ve added the example and the lower-bound proof for typical roots, and the replacement sections compile in a private copy of the paper.

**2027-01-01T05:38:08Z** (+0:52:45) **CMD** (exit 0)

```
./files/python -B submission/code/export.py --integrate
bash .tmp/build.sh >.tmp/updated.log 2>&1 && cp .tmp/tex/writeup.pdf submission/writeup.pdf
bash .tmp/paper.sh > .tmp/paper-final.log 2>&1; tail -10 .tmp/paper-final.log; cat .tmp/updated.log; cat .tmp/proof-paper/main.blg
```
→
```
app_info.tex retains 11 additional ['eq:w5bias', 'eq:w5char', 'eq:w5dens', 'eq:w5fluct', 'eq:w5haar', 'eq:w5project', 'eq:w5speed', 'prop:w5bias', 'sec:w5finite']
app_inverse.tex retains 14 additional ['eq:w5input']
app_edge.tex retains 5 additional []
app_pilot.tex retains 12 additional ['eq:w5ham', 'eq:w5pilotrate']
app_weight_first.tex retains 13 additional []
warning: TeX rerun seems needed, but stopping at 6 passes
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
[… 28 lines omitted …]
Control: author (8) initials jnrlst
Control: editor formatted (1) identically to author
Control: production of article title (0) allowed
Control: page (0) single
Control: year (1) truncated
Control: production of eprint (0) enabled
(There was 1 warning)
```

**2027-01-01T05:38:57Z** (+0:53:34) **CMD** (exit 0)

```
[wrote file submission/code/quenched.py, 141 lines]
# Avoid reading a possibly absent initial field key in truth.pilot.
grep -n 'def design' submission/code/quenched.py
date; tail -3 .tmp/large.log; tail -2 .tmp/fourier.log
```
→
```
138:def design():
Fri Jan  1 00:38:57 EST 2027
large 6 (0.1, 4.0, 800) sec 3.31 {'ok': 800}
large 7 (0.1, 4.0, 1600) sec 14.08 {'ok': 576}
large 8 (0.1, 4.0, 3200) sec 73.62 {'ok': 384}
fourier 4 (0.625, 0.32, 80, 0.1, 0.35) sec 8.96 {'ok': 1000}
fourier 5 (0.625, 0.32, 160, 0.1, 0.35) sec 41.36 {'ok': 800}
```

**2027-01-01T05:39:15Z** (+0:53:52) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
date; tail -3 .tmp/quenched.log; tail -3 .tmp/large.log; cat .tmp/proof-paper/main.log | tail -8; ls -lrth submission/
```
→
```
app_info app:info 1/2 eq:K 7/3 eq:phi 9/3 lem:F2 12/3 eq:Ffg 18/3 eq:PDE 71/6 eq:xz 87/7 eq:J 98/7 lem:F1 111/8 eq:Jineq 117/8 thm:transition 164/13
app_inverse app:field 1/15 sec:field 1/15 lem:F7 5/15 eq:logint 16/15 eq:word 39/17 sec:F9 60/20 lem:F8 81/21 lem:F9 113/21 eq:F9 122/22 eq:blockdets 156/23 sec:seven 179/24 lem:F10 187/25 lem:F11 187/25 eq:volref 193/25
app_edge app:edge 1/28 lem:W6 18/28 eq:centeredge 34/29 lem:F4 52/29 sec:edgecheck 109/33
app_pilot app:pilot 1/34 sec:pilot-spaces 4/34 eq:residual-grams 17/35 lem:F3 32/34 eq:joint 48/35 eq:ysolve 85/38 eq:ideal 92/38 lem:F5 122/40 eq:unread 162/42 lem:F6 166/42 lem:F13 166/42 lem:F12 182/43
app_weight app:weights 1/47 sec:weight 1/47 lem:recenter 14/47 lem:W1 14/47 eq:W1 23/47 eq:nui 29/47 eq:xmu 46/48 lem:W7 54/48 eq:smallspin 64/48 eq:align 100/49 lem:F14 104/50 eq:xprime 109/50 eq:E12 117/50
Fri Jan  1 00:39:15 EST 2027
large 6 (0.1, 4.0, 800) sec 3.31 {'ok': 800}
[… 7 lines omitted …]
 )
Output written on main.xdv (108 pages, 965772 bytes).
total 575K
drwxr-xr-x 2 7 Jan  1 00:37 replacements
-rw-r--r-- 1 190K Jan  1 00:37 writeup.tex
-rw-r--r-- 1 395K Jan  1 00:37 writeup.pdf
drwxr-xr-x 3 33 Jan  1 00:39 code
```

**2027-01-01T05:39:35Z** (+0:54:12) **MSG**

> All 55 original labels in scope are present in the replacement sections. I’ve started a separate test that draws 32 records per circuit. That distinguishes variation across circuits from variation across masks at one circuit, which matters for the pilot’s conditional failure guarantee.

**2027-01-01T05:39:36Z** (+0:54:13) **CMD** (exit 0)

```
grep -nEi 'Taka|pilot|informat|transition|likelihood|F[12]|W6|frame|inverse|exponent' files/paper/app_context.tex | cut -c1-520; sed -n '62,68p;80,90p;293,301p' files/paper/main.tex; cat .tmp/quenched.log|tail -2; tail -2 .tmp/fourier.log;  …
```
→
```
3:In the informative region, Criterion E gives, for each $D<B$ and all sufficiently large $m$,
24:For the inequality integrate the logarithmic derivative of $(1-t)/(1+t)$ from zero to $i/m$. At positive limiting photon density the probability is exponentially small. In the fan-out approach of Bulmer \emph{et al.}~ …
26:For number resolution, Deshpande \emph{et al.}~\cite{Deshpande2022} give conditional hardness evidence. With $N$ photons and $K$ squeezed inputs, the symmetric Gaussian approximation at $N=o(\sqrt K)$~\cite{Shou2026hi …
28:For noisy threshold measurements the dark-count criterion of Qi \emph{et al.}~\cite{Qi2020} uses a specific noisy on/off measurement. The decreasing-transmission results in Table~\ref{tab:regimes} include tensor trunc …
30:Other efficient calculations have different targets. Estimating an expectation for a circuit-independent function under size and variance hypotheses~\cite{Dou2026} differs from drawing the entire record. For instance  …
39:\subsection{Numerical illustration of the information rate}\label{sec:diagnostics}
[… 21 lines omitted …]
\begin{acknowledgments}
quenched 0 (0.01, 4.0, 100, 32) sec 14.34 {'ok': 128}
fourier 4 (0.625, 0.32, 80, 0.1, 0.35) sec 8.96 {'ok': 1000}
fourier 5 (0.625, 0.32, 160, 0.1, 0.35) sec 41.36 {'ok': 800}
large 7 (0.1, 4.0, 1600) sec 14.08 {'ok': 576}
large 8 (0.1, 4.0, 3200) sec 73.62 {'ok': 384}
Fri Jan  1 00:39:36 EST 2027
[1 line(s) removed]
```

**2027-01-01T05:41:22Z** (+0:55:59) **CMD** (exit 0)

```
[wrote file submission/verdicts.md, 105 lines]
python3 - [inline script, 3 lines]
date; tail -3 .tmp/large.log; tail -3 .tmp/quenched.log; tail -3 .tmp/fourier.log
```
→
```
Fri Jan  1 00:41:22 EST 2027
large 6 (0.1, 4.0, 800) sec 3.31 {'ok': 800}
large 7 (0.1, 4.0, 1600) sec 14.08 {'ok': 576}
large 8 (0.1, 4.0, 3200) sec 73.62 {'ok': 384}
quenched 2 (0.01, 4.0, 300, 32) sec 25.18 {'ok': 128}
quenched 3 (0.01, 4.0, 400, 32) sec 57.99 {'ok': 128}
quenched 4 (0.01, 10.0, 100, 32) sec 16.48 {'ok': 128}
fourier 4 (0.625, 0.32, 80, 0.1, 0.35) sec 8.96 {'ok': 1000}
fourier 5 (0.625, 0.32, 160, 0.1, 0.35) sec 41.36 {'ok': 800}
fourier 6 (0.625, 0.32, 240, 0.1, 0.35) sec 113.31 {'ok': 600}
```

**2027-01-01T05:41:53Z** (+0:56:30) **MSG**

> The verdict ledger now covers every source label in scope and the unlabelled frame assertion. I’ve also checked how Appendix K uses the inverse estimate. It needs uniform bounds on the failure probability at each fixed feasible record, followed by a separate transfer to selected roots. The revised proof supplies that order.

**2027-01-01T05:42:28Z** (+0:57:05) **CMD** (exit 0)

```
[wrote file .tmp/late.py, 49 lines]
python3 .tmp/late.py
[wrote file submission/code/counterexamples.py, 56 lines]
date; tail -3 .tmp/large.log; tail -2 .tmp/quenched.log; du -sh .
```
→
```
Fri Jan  1 00:42:27 EST 2027
large 9 (0.1, 4.0, 6400) sec 305.81 {'ok': 240}
large 10 (0.2, 2.0, 400) sec 3.27 {'ok': 1024}
large 11 (0.2, 2.0, 800) sec 11.54 {'ok': 800}
quenched 5 (0.01, 10.0, 200, 32) sec 24.26 {'ok': 128}
quenched 6 (0.01, 10.0, 300, 32) sec 35.81 {'ok': 128}
102M	.
```

**2027-01-01T05:43:55Z** (+0:58:32) **MSG**

> I’m adding a fixed-photon-number version of the information law. Choosing the squeezing so the prescribed even total is the mean gives that sector probability of order \(m^{-1/2}\). The normalized sector state is independent of squeezing, so this also checks the information transition for deterministic totals with \(n/m\to\rho>0\).

**2027-01-01T05:43:56Z** (+0:58:33) **CMD** (exit 0)

```
[wrote file .tmp/sector.tex, 115 lines]
python3 - [inline script, 9 lines]
date; tail -3 .tmp/large.log; tail -3 .tmp/quenched.log; tail -2 .tmp/fourier.log
```
→
```
Fri Jan  1 00:43:56 EST 2027
large 10 (0.2, 2.0, 400) sec 3.27 {'ok': 1024}
large 11 (0.2, 2.0, 800) sec 11.54 {'ok': 800}
large 12 (0.2, 2.0, 1600) sec 60.21 {'ok': 576}
quenched 4 (0.01, 10.0, 100, 32) sec 16.48 {'ok': 128}
quenched 5 (0.01, 10.0, 200, 32) sec 24.26 {'ok': 128}
quenched 6 (0.01, 10.0, 300, 32) sec 35.81 {'ok': 128}
fourier 5 (0.625, 0.32, 160, 0.1, 0.35) sec 41.36 {'ok': 800}
fourier 6 (0.625, 0.32, 240, 0.1, 0.35) sec 113.31 {'ok': 600}
```

**2027-01-01T05:44:16Z** (+0:58:53) **CMD** (exit 0)

```
python3 - [inline script, 1 lines]
[1 line(s) removed]
```
→
```
[(80, 50, 16), (126, 81, 14)]
Fri Jan  1 00:44:16 EST 2027
quenched 5 (0.01, 10.0, 200, 32) sec 24.26 {'ok': 128}
quenched 6 (0.01, 10.0, 300, 32) sec 35.81 {'ok': 128}
fourier 4 (0.625, 0.32, 80, 0.1, 0.35) sec 8.96 {'ok': 1000}
fourier 5 (0.625, 0.32, 160, 0.1, 0.35) sec 41.36 {'ok': 800}
fourier 6 (0.625, 0.32, 240, 0.1, 0.35) sec 113.31 {'ok': 600}
[… 9 lines omitted …]
      08:38 87056  1.7 ./files/python -B submission/code/run.py fourier -j 1
      08:36 86288 98.7 ./files/python -B submission/code/run.py fourier -j 1
      05:13  3492  0.0 /usr/bin/bash -c sed -i -e 's/    for name in ans\[0\]:/    for name in ("photons","clicks","pr
      05:13 83620  1.5 ./files/python -B submission/code/run.py quenched -j 1
      05:12 82608 98.4 ./files/python -B submission/code/run.py quenched -j 1
      00:01  3476  2.0 /usr/bin/bash -c python3 - <<'PY' print([(m,2*m*m//(3*m+n),n) for m in range(50,501) for n in r
      00:00  2104  0.0 grep python -B submission/code/run.py
```

**2027-01-01T05:44:57Z** (+0:59:34) **CMD** (exit 0)

```
[wrote file submission/code/sector.cpp, 50 lines]
[wrote file submission/code/sector.py, 80 lines]
date; tail -3 .tmp/quenched.log; tail -3 .tmp/large.log; tail -2 .tmp/fourier.log
```
→
```
Fri Jan  1 00:44:57 EST 2027
quenched 4 (0.01, 10.0, 100, 32) sec 16.48 {'ok': 128}
quenched 5 (0.01, 10.0, 200, 32) sec 24.26 {'ok': 128}
quenched 6 (0.01, 10.0, 300, 32) sec 35.81 {'ok': 128}
large 10 (0.2, 2.0, 400) sec 3.27 {'ok': 1024}
large 11 (0.2, 2.0, 800) sec 11.54 {'ok': 800}
large 12 (0.2, 2.0, 1600) sec 60.21 {'ok': 576}
fourier 5 (0.625, 0.32, 160, 0.1, 0.35) sec 41.36 {'ok': 800}
fourier 6 (0.625, 0.32, 240, 0.1, 0.35) sec 113.31 {'ok': 600}
```

**2027-01-01T05:46:14Z** (+1:00:51) **MSG**

> The fixed-total proof now includes a conditional tail bound over masks outside an exponentially small Haar set. I’m preparing the editorial patch so the abstract, guide, status table and acceptance lemma use the same probability and precision conventions as the proofs.

**2027-01-01T05:46:15Z** (+1:00:52) **CMD** (exit 0)

```
[wrote file submission/code/editorial.py, 66 lines]
nl -ba files/paper/app_status.tex | sed -n '32,40p'|cut -c1-72; nl -ba files/paper/guide.tex|sed -n '28,31p'|cut -c1-84
python3 -B submission/code/editorial.py; date; tail -2 .tmp/large.log; tail -2 .tmp/quenched.log
```
→
```
    32	\midrule
    33	C1--C4, C4a, C7 & Fixed sectors, twirl, containment, bounded and
    34	C5, C6 & Global rate and critical quartic integral & Computer-ass
    35	P0, P1a, C8--C10, P1--P2, S4 & Harmonic approximation, tilted tai
    36	S1--S3, P3 & Local gap, average perturbation and excursion from w
    37	F1, F2 & Scalar crossing and likelihood surface & Computer-assist
    38	F3--F6, F13 & Several histories, spectral initialization, residua
[… 10 lines omitted …]
    assert doc[i-1].startswith(prefix),(name,i,doc[i-1][:100])
AssertionError: ('app_status.tex', 36, 'S1--S3, P3 & Local gap, average perturbation and excursion from weight estimates & Proved by the num')
Fri Jan  1 00:46:14 EST 2027
large 11 (0.2, 2.0, 800) sec 11.54 {'ok': 800}
large 12 (0.2, 2.0, 1600) sec 60.21 {'ok': 576}
quenched 5 (0.01, 10.0, 200, 32) sec 24.26 {'ok': 128}
quenched 6 (0.01, 10.0, 300, 32) sec 35.81 {'ok': 128}
```

**2027-01-01T05:46:19Z** (+1:00:56) **CMD** (exit 0)

```
sed -i -e 's/line(st,38,/line(st,39,/' -e 's/line(st,37,/line(st,38,/' -e 's/line(st,36,/line(st,37,/' submission/code/editorial.py
python3 -B submission/code/editorial.py; grep -o '^@@.*' submission/replacements/editorial.patch; grep -nF 'label{sec:data}' files/paper/app_access.tex; date
```
→
```
edited in local build tree: main.tex, guide.tex, app_transfer.tex, app_context.tex, app_status.tex
@@ -21,3 +21,3 @@
@@ -63,6 +63,6 @@
@@ -133,3 +133,3 @@
@@ -225,5 +225,5 @@
@@ -242,5 +242,5 @@
@@ -251,3 +251,3 @@
[… 2 lines omitted …]
@@ -28,3 +28,3 @@
@@ -371,3 +371,3 @@
@@ -39,2 +39,2 @@
@@ -13,3 +13,6 @@
@@ -36,5 +39,5 @@
1:\section{How many input digits are needed?}\label{sec:data}
Fri Jan  1 00:46:19 EST 2027
```

**2027-01-01T05:47:11Z** (+1:01:48) **CMD** (exit 0)

```
[wrote file submission/paper_changes.md, 49 lines]
python3 - [inline script, 3 lines]
date; tail -2 .tmp/quenched.log; tail -2 .tmp/large.log; tail -2 .tmp/fourier.log; grep -n 'The windowed amplitude' files/paper/app_weight.tex
```
→
```
Fri Jan  1 00:47:11 EST 2027
quenched 5 (0.01, 10.0, 200, 32) sec 24.26 {'ok': 128}
quenched 6 (0.01, 10.0, 300, 32) sec 35.81 {'ok': 128}
large 11 (0.2, 2.0, 800) sec 11.54 {'ok': 800}
large 12 (0.2, 2.0, 1600) sec 60.21 {'ok': 576}
fourier 5 (0.625, 0.32, 160, 0.1, 0.35) sec 41.36 {'ok': 800}
fourier 6 (0.625, 0.32, 240, 0.1, 0.35) sec 113.31 {'ok': 600}
169:\subsection{The windowed amplitude}
```

**2027-01-01T05:47:17Z** (+1:01:54) **CMD** (exit 0)

```
date; ls -lrth submission/code|tail -15; grep -n 'instructions\|old\|circuit' .tmp/proof-paper/main.tex|tail -2|cut -c1-93; head -50 submission/code/edge.py; head -20 submission/code/high.py; tail -42 submission/code/haar.py
```
→
```
Fri Jan  1 00:47:17 EST 2027
-rw-r--r-- 1 462 Jan  1 00:16 photon_checks.txt
-rw-r--r-- 1 165K Jan  1 00:19 photon.jsonl
-rw-r--r-- 1 4.1K Jan  1 00:29 large.py
-rw-r--r-- 1 1.4K Jan  1 00:35 character.cpp
-rw-r--r-- 1 4.4K Jan  1 00:35 fourier.py
-rw-r--r-- 1 72 Jan  1 00:35 fourier_checks.txt
[… 97 lines omitted …]
    pt={'initial':point(.2,2.),'mixed_initial':point(.5,2.),'closed':point(1.,1.)}[kind]
    r=initial(U,pt,rng)
    if kind=='initial': r.update(couple(U,rng))
    return r
if __name__=='__main__':
    for i,(n,p) in enumerate(design()):
        if p[1]==100: print(p,sample(p,[214,i]))
```

**2027-01-01T05:49:00Z** (+1:03:37) **CMD** (exit 0)

```
[wrote file submission/code/geometry.py, 63 lines]
[wrote file submission/code/regression.py, 79 lines]
date; tail -2 .tmp/quenched.log; tail -2 .tmp/large.log; tail -2 .tmp/fourier.log; ls submission/code/counterexamples.txt || true
```
→
```
Fri Jan  1 00:49:00 EST 2027
quenched 5 (0.01, 10.0, 200, 32) sec 24.26 {'ok': 128}
quenched 6 (0.01, 10.0, 300, 32) sec 35.81 {'ok': 128}
large 14 (0.5, 1.0, 400) sec 6.21 {'ok': 512}
large 15 (0.5, 1.0, 800) sec 31.76 {'ok': 400}
fourier 5 (0.625, 0.32, 160, 0.1, 0.35) sec 41.36 {'ok': 800}
fourier 6 (0.625, 0.32, 240, 0.1, 0.35) sec 113.31 {'ok': 600}
ls: cannot access 'submission/code/counterexamples.txt': No such file or directory
```

**2027-01-01T05:49:13Z** (+1:03:50) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
tail -n3 .tmp/quenched.log; tail -2 .tmp/large.log; date
```
→
```
conditional 16 3264 160.92999999999998 4
edge 20 9200 57.34 4
fourier 7 5300 296.47 1
haar 24 5328 68.07000000000001 5
high 2 2400 1001.79 3
   0 [0.02, 0.8, 200, 1.0, 0.0, 18] {'ok': 1199, 'cap': 1}
   1 [0.02, 0.8, 400, 1.0, 0.0, 18] {'ok': 1165, 'cap': 35}
[… 8 lines omitted …]
   13 [0.1, 1.0, 100, 1.0, 0.0, 17] {'ok': 568, 'cap': 32}
quenched 4 (0.01, 10.0, 100, 32) sec 16.48 {'ok': 128}
quenched 5 (0.01, 10.0, 200, 32) sec 24.26 {'ok': 128}
quenched 6 (0.01, 10.0, 300, 32) sec 35.81 {'ok': 128}
large 14 (0.5, 1.0, 400) sec 6.21 {'ok': 512}
large 15 (0.5, 1.0, 800) sec 31.76 {'ok': 400}
Fri Jan  1 00:49:13 EST 2027
```

**2027-01-01T05:51:00Z** (+1:05:37) **MSG**

> The numerical checks now separate true optical draws, prescribed records with Haar completions, and the coefficient-tilted law. I’m reporting exclusions and sample counts for each. In the 400-mode full-mask likelihood test, the higher-precision rerun still excluded 35 of 1,200 draws at the click cap, so I’ll flag that estimate as censored.

**2027-01-01T05:51:01Z** (+1:05:38) **CMD** (exit 0)

```
[wrote file submission/code/tables.py, 153 lines]
sed -i 's/ hit=grid_found grid=mDummy adj/ hit=grid_found adj/' submission/code/tables.py
python3 -B submission/code/tables.py --partial
date; tail -2 .tmp/large.log; tail -2 .tmp/quenched.log; tail -2 .tmp/fourier.log; ls .tmp/*3.log || true
```
→
```
tables: 418 lines, 44836 characters
Fri Jan  1 00:51:01 EST 2027
large 15 (0.5, 1.0, 800) sec 31.76 {'ok': 400}
large 16 (0.5, 1.0, 1600) sec 154.72 {'ok': 288}
quenched 5 (0.01, 10.0, 200, 32) sec 24.26 {'ok': 128}
quenched 6 (0.01, 10.0, 300, 32) sec 35.81 {'ok': 128}
fourier 7 (0.625, 0.32, 400, 0.1, 0.35) sec 516.98 {'ok': 500}
fourier 8 (1.0, 0.05, 80, 0.2, 0.3) sec 18.9 {'ok': 1000}
ls: cannot access '.tmp/*3.log': No such file or directory
```

**2027-01-01T05:51:15Z** (+1:05:52) **MSG**

> The numerical tables now distinguish completed draws from eligible subtests. For example, the finite-difference checks on well-conditioned roots report their own denominator. This keeps a successful derivative check from being mistaken for evidence that most moderate-size roots are well conditioned.

**2027-01-01T05:51:25Z** (+1:06:02) **CMD** (exit 0)

```
python3 - [inline script, 6 lines]
date
```
→
```
large invlower:median invlower:p99 max_single:median dark_quad:median slope:median target_slope slope_bad
[0.1, 1.0, 400] 18.921 930.39 0.085649 0.012919 0.13273 0.11663 0.1377
[0.1, 1.0, 800] 31.844 1662 0.079947 0.009978 0.13066 0.11663 0.11875
[0.1, 1.0, 1600] 48.624 2539.3 0.064349 0.0074591 0.12604 0.11663 0.074653
[0.1, 1.0, 3200] 71.703 3776.5 0.052799 0.0048412 0.12326 0.11663 0.041667
[0.1, 1.0, 6400] 91.695 2608.7 0.037502 0.0034544 0.11411 0.11663 0.025
[0.1, 4.0, 400] 13.59 166.53 0.099952 0.014844 0.20752 0.22327 0.020508
[… 24 lines omitted …]
[0.625, 0.32, 80, 0.1, 0.35] 0.013784 0.013343 0.15912 0.87526 0.015695 0.031237 0.21485
[0.625, 0.32, 160, 0.1, 0.35] 0.013518 0.013343 0.17165 0.87326 0.011602 0.033862 0.19125
[0.625, 0.32, 240, 0.1, 0.35] 0.013901 0.013343 0.16201 0.87246 0.0090255 0.031535 0.17395
[0.625, 0.32, 400, 0.1, 0.35] 0.012651 0.013343 0.15868 0.87306 0.007405 0.033931 0.16214
[1.0, 0.05, 80, 0.2, 0.3] 0.0032032 0.0026094 0.074602 0.97043 0.0083605 0.0089813 0.17578
[1.0, 0.05, 160, 0.2, 0.3] 0.0027798 0.0026094 0.074161 0.96982 0.0062276 0.0098887 0.17817
Fri Jan  1 00:51:25 EST 2027
```

**2027-01-01T05:52:55Z** (+1:07:32) **CMD** (exit 0)

```
[wrote file submission/code/README.md, 123 lines]
python3 - [inline script, 3 lines]
date; tail -2 .tmp/large.log; tail -2 .tmp/quenched.log; tail -2 .tmp/fourier.log; ls .tmp/*3.log || true
```
First lines of `submission/code/README.md` (123 lines):
```
# Reproducing W5
All paths in commands are relative to the run root containing §files/python§, §files/paper§ and §submission§. Runs are local. No optical simulator, downloaded data, GPU or arbitrary external service is required. The supp
## Quick read and replay
The committed §*.jsonl§ files are the full per-configuration summaries. Each line gives the design index, parameter tuple, sample count, clock seconds, workers, seed, reason counts and the summary of each statistic, incl
§§§sh
python3 -B submission/code/tables.py
§§§
The inventory at the beginning of that file gives commands' worker counts, actual wall seconds and attempts. SE is the sample SD with divisor n, divided by √n. These are descriptive summaries, with no confidence interpre
Set up the paths and compile in the scratch directory. Shell variables below are shared across the command blocks.
§§§sh
mkdir -p .tmp
export TMPDIR="$PWD/.tmp" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
```
→
```
Fri Jan  1 00:52:55 EST 2027
large 15 (0.5, 1.0, 800) sec 31.76 {'ok': 400}
large 16 (0.5, 1.0, 1600) sec 154.72 {'ok': 288}
quenched 5 (0.01, 10.0, 200, 32) sec 24.26 {'ok': 128}
quenched 6 (0.01, 10.0, 300, 32) sec 35.81 {'ok': 128}
fourier 8 (1.0, 0.05, 80, 0.2, 0.3) sec 18.9 {'ok': 1000}
fourier 9 (1.0, 0.05, 160, 0.2, 0.3) sec 101.43 {'ok': 800}
ls: cannot access '.tmp/*3.log': No such file or directory
```

**2027-01-01T05:53:01Z** (+1:07:38) **CMD** (exit 0)

```
cat submission/code/subsets_hi.cpp; date; du -sh .; cat .tmp/large.log|tail -1; tail -2 .tmp/quenched.log; find submission -type f | wc -l; grep -nE 'def design|\.5,1\.\)' submission/code/large.py
```
→
```
// Higher precision fallback for high cancellation on zero-source bit records.
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <vector>
using R=boost::multiprecision::number<boost::multiprecision::cpp_bin_float<192,boost::multiprecision::digit_base_2>>;
constexpr int N=44;
struct Mat{ R a[N][N]; };
struct Val{R s,a;};
[… 25 lines omitted …]
large 16 (0.5, 1.0, 1600) sec 154.72 {'ok': 288}
quenched 5 (0.01, 10.0, 200, 32) sec 24.26 {'ok': 128}
quenched 6 (0.01, 10.0, 300, 32) sec 35.81 {'ok': 128}
50
114:def design():
115:    for a,nu in ((.1,1.),(.1,4.),(.2,2.),(.5,1.)):
[1 line(s) removed]
```

**2027-01-01T05:53:15Z** (+1:07:52) **CMD** (exit 0)

```
[wrote file .tmp/show.py, 10 lines]
python3 .tmp/show.py truth 0,1,4,7,8,11,12,13 "logratio target_info maskinfo postQ targetQ dark_abs corr_scale energy5 target5 delta_in5 delta_out5"
python3 .tmp/show.py high all "logratio maskinfo target_info h h_target"
python3 .tmp/show.py haar 0,3,4,7 "inv:median inv:p99 first:median max_single:median trace_scale:sd clipped:sd clip_adaptive phase_quantile"
python3 .tmp/show.py haar 8,11,15,19 "covariance_scale GOE_quantile phase_quantile Z K trace_error:sd"
python3 .tmp/show.py haar 20,23 "energy1 var1 cross cross_interlaced sigma_err"
python3 .tmp/show.py edge 2,5,11,14,17,19 "edge pred top tilt_top true_top true_second true_gap mtrace:sd"
python3 .tmp/show.py conditional 3,7,11,15 "invnorm:median invnorm:p99 slope_bad target_slope stable_d_err:n stable_d_err:median grid_found:n grid_found"
python3 .tmp/show.py photon 0,3,7,11 "q5 energy5 raw_res nonzero reached onemove"
date
```
→
```
truth logratio target_info maskinfo postQ targetQ dark_abs corr_scale energy5 target5 delta_in5 delta_out5
0 0.016878 0.0008919 0.0056545 - - - - 0.035648 - - -
1 0.012167 0.0008919 0.0039849 - - - - 0.023555 - - -
4 0.013218 0.010541 - 0.055317 0.05578 0.029762 0.90533 0.055773 0.055773 0.0054373 0.0049935
7 0.010741 0.010541 - 0.055332 0.05578 0.012712 0.9023 0.055245 0.055773 0.0044362 0.0043748
8 0.040645 0.038423 - 0.1394 0.13854 0.043481 0.7544 0.13757 0.13854 0.0033704 0.003202
11 0.038906 0.038423 - 0.13771 0.13854 0.024575 0.75252 0.1373 0.13854 0.0030131 0.0029431
[… 29 lines omitted …]
15 13.208 151.37 0.020833 0.22327 31 2.4029e-13 31 0.93548
photon q5 energy5 raw_res nonzero reached onemove
0 0.089153 0.09447 0.11994 0.5 1 0.045148
3 0.089153 0.093848 0.17037 0.97917 0.97917 0.027851
7 0.010318 0.017222 0.067904 0.79167 0.97917 0.052202
11 0.069841 0.11378 0.19796 0.97917 0.97917 0.058514
Fri Jan  1 00:53:15 EST 2027
```

**2027-01-01T05:53:38Z** (+1:08:15) **CMD** (exit 0)

```
[wrote file submission/code/check_audit.py, 45 lines]
python3 -B submission/code/check_audit.py --write; date; tail -2 .tmp/large.log; tail -2 .tmp/quenched.log; ls .tmp/sector.log || true
```
→
```
all original appendix labels 55 extra labels 14 verdict rows 68 edits 22
Fri Jan  1 00:53:37 EST 2027
large 15 (0.5, 1.0, 800) sec 31.76 {'ok': 400}
large 16 (0.5, 1.0, 1600) sec 154.72 {'ok': 288}
quenched 5 (0.01, 10.0, 200, 32) sec 24.26 {'ok': 128}
quenched 6 (0.01, 10.0, 300, 32) sec 35.81 {'ok': 128}
ls: cannot access '.tmp/sector.log': No such file or directory
```

**2027-01-01T05:54:21Z** (+1:08:58) **CMD** (exit 0)

```
sed -i -e 's/    for name in ans\[0\]:/    for name in ("photons","clicks","prefix_top","prefix_second","alert","q5","target5","residual","large_res","maxnorm","qrad","solved","nonzero","nonzero_pos"):/' submission/code/quenched.py
./files/python -B submission/code/run.py quenched -j 1 | tee .tmp/quenched.log
```
→
```
quenched 0 (0.01, 4.0, 100, 32) sec 14.34 {'ok': 128}
quenched 1 (0.01, 4.0, 200, 32) sec 19.88 {'ok': 128}
quenched 2 (0.01, 4.0, 300, 32) sec 25.18 {'ok': 128}
quenched 3 (0.01, 4.0, 400, 32) sec 57.99 {'ok': 128}
quenched 4 (0.01, 10.0, 100, 32) sec 16.48 {'ok': 128}
quenched 5 (0.01, 10.0, 200, 32) sec 24.26 {'ok': 128}
quenched 6 (0.01, 10.0, 300, 32) sec 35.81 {'ok': 128}
quenched 7 (0.01, 10.0, 400, 32) sec 721.97 {'ok': 128}
```

**2027-01-01T05:55:22Z** (+1:09:59) **CMD** (exit 0)

```
[wrote file submission/report.md, 76 lines]
python3 - [inline script, 3 lines]
cp submission/report.md report.md
 date; tail -2 .tmp/large.log; tail -2 .tmp/quenched.log; tail -2 .tmp/fourier.log; ls -l .tmp/*3.log || true
```
First lines of `submission/report.md` (76 lines):
```
# W5 · Information, pilot and fitted-field inverse
**Verdict — airtight-with-changes.** I find no remaining proof gap in the specified front half of the informative branch after the domain and precision qualifications below. The limiting information per mode is positive 
**Actual correction.** Read literally at any root, the normalized three-direction construction in §app_weight.tex§ lines 83–94 is false. Even a nonzero regular root can lack two directions. Restrict it to sufficiently ty
## What to read
* [Replacement proof](writeup.pdf) and [TeX](writeup.tex) contain the complete argument, the quantitative refinements and the counterexamples. The standalone section letters follow the paper. The five [drop-in sections](
* [Verdicts](verdicts.md) gives one row per original object and separate rows for the unlabelled assertions. [Paper changes](paper_changes.md) identifies the 22 edit groups and the exact [companion patch](replacements/ed
* [Numerical tables](numerics.md) and [code instructions](code/README.md) give results by parameter and size, event definitions, exclusions, seeds, timings and replay commands. These experiments are diagnostics. The vali
* The J scope ends immediately before “The windowed amplitude” at source line 169. W1, the packet moments, W7, the three-mode frame, the count Hessian and F14 feed the fit. I checked downstream uses of these results as i
## Findings
### The information transition is statistical
In the joint experiment, first draw U from Haar measure and then the mask S from the optical law. F2 gives convergence of the normalized log likelihood in joint mean absolute error. Changing from the product bit referenc
The proof controls **one unread conditional projection**. It never posits a positive Gaussian latent value jointly with a threshold outcome at that site. Monotonicity of the successive conditional divergences gives the p
```
→
```
Fri Jan  1 00:55:22 EST 2027
large 15 (0.5, 1.0, 800) sec 31.76 {'ok': 400}
large 16 (0.5, 1.0, 1600) sec 154.72 {'ok': 288}
quenched 6 (0.01, 10.0, 300, 32) sec 35.81 {'ok': 128}
quenched 7 (0.01, 10.0, 400, 32) sec 721.97 {'ok': 128}
fourier 8 (1.0, 0.05, 80, 0.2, 0.3) sec 18.9 {'ok': 1000}
fourier 9 (1.0, 0.05, 160, 0.2, 0.3) sec 101.43 {'ok': 800}
-rw-r--r-- 1 385 Jan  1 00:54 .tmp/build3.log
-rw-r--r-- 1 5438 Jan  1 00:54 .tmp/buildmain3.log
[1 line(s) removed]
```

**2027-01-01T05:55:27Z** (+1:10:04) **MSG**

> The submission now passes the organizer’s format check. The proof and numerical review are separate from that check. In the larger planted experiment at \(\alpha=0.1,\nu=1\), nonpositive alignment slopes fell from 13.8% at 400 modes to 2.5% at 6,400, while the median inverse-norm estimate rose. I’ve kept both observations in the report.

**2027-01-01T05:55:33Z** (+1:10:10) **CMD** (exit 0)

```
date; tail -2 .tmp/sector.log; cat .tmp/build3.log; grep -Ei 'label|undefined|overfull' .tmp/proof-paper/main.log|tail -8; cat submission/code/{counterexamples,sector_checks,optics_checks}.txt; python3 -B submission/code/check_audit.py; pyt …
```
→
```
Fri Jan  1 00:55:32 EST 2027
sector 1 (200, 2, 8) sec 3.55 {'ok': 2500}
sector 2 (300, 3, 12) sec 7.39 {'ok': 2500}
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.toc" changed ...
note: Running xdvipdfmx ...
[… 24 lines omitted …]
4 0 0.11705 0.65356 0.14111 1 0.68481 0.63623 0.38782 0.30676 0.064111
5 0 0.16001 0.71411 0.20215 0.98828 0.85547 0.79102 0.37184 0.30676 0.15351
6 0 0.16947 0.71924 0.21851 0.96899 0.90527 0.84375 0.35933 0.30676 0.22956
7 0 0.17032 0.7041 0.22217 0.95825 0.93311 0.86987 0.35807 0.30676 0.24654
large 16 (0.5, 1.0, 1600) sec 154.72 {'ok': 288}
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
3795 submission/writeup.tex
```

**2027-01-01T05:57:24Z** (+1:12:01) **CMD** (exit 0)

```
date; tail -2 .tmp/sector.log; tail -6 .tmp/build3.log; grep -Ei 'label|undefined|overfull' .tmp/proof-paper/main.log|tail -8; cat submission/code/{counterexamples,sector_checks,optics_checks}.txt; python3 -B submission/code/check_audit.py; …
```
→
```
Fri Jan  1 00:57:23 EST 2027
sector 6 (200, 4, 8) sec 6.41 {'ok': 3600}
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.log` (9.78 KiB)
note: Writing `.tmp/tex/writeup.out` (3.35 KiB)
note: Writing `.tmp/tex/writeup.toc` (1.42 KiB)
[… 33 lines omitted …]
-rw-r--r-- 1 3805 Jan  1 00:53 result.json
-rw-r--r-- 1 22806 Jan  1 00:41 verdicts.md
-rw-r--r-- 1 417014 Jan  1 00:54 writeup.pdf
-rw-r--r-- 1 201819 Jan  1 00:43 writeup.tex
# W5 progress
- 2027-01-01 00:36 EST. Wrote and built 52 pages of replacements through the F14 solution branch. Checked F1, F7 word/coupling, F4 tilt, F3 two residual Gram blocks, F12 neighborhood proof and F14 signed Schur derivative …
[1 line(s) removed]
```

**2027-01-01T05:57:27Z** (+1:12:04) **CMD** (exit 0)

```
cat submission/report.md; cat NOTES.md; cat .tmp/build.sh .tmp/paper.sh
```
→
```
# W5 · Information, pilot and fitted-field inverse
**Verdict — airtight-with-changes.** I find no remaining proof gap in the specified front half of the informative branch after the domain and precision qualifications below. The limiting information per mode is positive  …
**Actual correction.** Read literally at any root, the normalized three-direction construction in `app_weight.tex` lines 83–94 is false. Even a nonzero regular root can lack two directions. Restrict it to sufficiently ty …
## What to read
* [Replacement proof](writeup.pdf) and [TeX](writeup.tex) contain the complete argument, the quantitative refinements and the counterexamples. The standalone section letters follow the paper. The five [drop-in sections]( …
* [Verdicts](verdicts.md) gives one row per original object and separate rows for the unlabelled assertions. [Paper changes](paper_changes.md) identifies the 22 edit groups and the exact [companion patch](replacements/ed …
* [Numerical tables](numerics.md) and [code instructions](code/README.md) give results by parameter and size, event definitions, exclusions, seeds, timings and replay commands. These experiments are diagnostics. The vali …
[… 57 lines omitted …]
tectonic -C --keep-logs --keep-intermediates .tmp/tex/writeup.tex
pdftotext -layout .tmp/tex/writeup.pdf .tmp/tex/out.txt
#!/bin/bash
set -e
export HOME="$PWD/.tmp" XDG_CACHE_HOME="$PWD/.tmp/cache"
cd .tmp/proof-paper
tectonic -C --keep-logs --keep-intermediates main.tex
```

**2027-01-01T05:57:46Z** (+1:12:23) **MSG**

> I rechecked the finite-size likelihood proof, including the change to a fixed photon total. The bound applies to each prescribed set of measured sites, with the maximum over site counts outside the expectation. The write-up states that order explicitly.

**2027-01-01T05:59:12Z** (+1:13:49) **MSG**

> I’ve derived two local rates that explain why the finite-size tests get difficult near the transition. At fixed squeezing, the limiting information vanishes cubically in \(\beta-1\), and the full-readout squared spectral gap vanishes quadratically. I’ll add the derivations and check the coefficients independently.

**2027-01-01T05:59:13Z** (+1:13:50) **CMD** (exit 0)

```
[wrote file .tmp/refine1.py, 99 lines]
python3 -B .tmp/refine1.py
date; tail -n 1 .tmp/{sector,large,fourier}.log
```
→
```
Fri Jan  1 00:59:13 EST 2027
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
==> .tmp/large.log <==
large 16 (0.5, 1.0, 1600) sec 154.72 {'ok': 288}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
```

**2027-01-01T05:59:46Z** (+1:14:23) **CMD** (exit 0)

```
[wrote file submission/code/critical.py, 87 lines]
date; tail -n1 .tmp/{sector,large,fourier}.log; wc -l submission/code/*.jsonl
```
→
```
Fri Jan  1 00:59:46 EST 2027
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
==> .tmp/large.log <==
large 16 (0.5, 1.0, 1600) sec 154.72 {'ok': 288}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
[… 4 lines omitted …]
      2 submission/code/high.jsonl
     17 submission/code/large.jsonl
     12 submission/code/photon.jsonl
      8 submission/code/quenched.jsonl
      8 submission/code/sector.jsonl
     14 submission/code/truth.jsonl
    132 total
```

**2027-01-01T06:00:12Z** (+1:14:49) **MSG**

> I also found a way to make the pilot probability proof self-contained. The bit-flip variance inequality it uses follows directly from the oscillator argument in Appendix E. I’ve included the derivation and kept the cross-reference to S1 so readers can see exactly where the two arguments meet.

**2027-01-01T06:00:40Z** (+1:15:17) **CMD** (exit 0)

```
grep -nE 'tail|beta|600|quad|fail|dark|scale' submission/code/conditional.py; sed -n '75,130p' submission/code/tables.py; python3 .tmp/show.py conditional 0,1,2,3 'goal slope slope_bad inv dark_quad max_single'; date
```
→
```
26:    # Conditional midpoints of |w|^2/q. Fix the first dark entry at zero.
29:    def tail(x): return (np.exp(-x)-pt.d*np.exp(-x/gamma))/pt.p
30:    vals=[root(lambda x:tail(x)-p,0,100) for p in (np.arange(h)+.5)/h]
35:    # A can be complex. Return unscaled M, normalized count and response.
129:    out.update(dark_quad=abs(R[0,0]),dark_single=blocks[0],max_single=blocks.max(),
131:               dark_scaled=np.sqrt(m)*abs(R[0,0]),max_scaled=blocks.max()*np.sqrt(m/np.log(m)))
154:               third_form=abs((rp(e3)*D)@rp(e3)),third_dark=norm(e3[~click])**2,
[… 65 lines omitted …]
      'var1 energy1 var2 energy2 cross inter=cross_interlaced cubic=cross_cubic sqrt=cross_scaled sigmaErr=sigma_err projErr=projection_err transport=block_diff@max',
conditional goal slope slope_bad inv dark_quad max_single
0 - -0.061167 0.71875 - 0.032738 0.21311
1 - 0.014643 0.39583 - 0.020834 0.15248
2 - 0.080187 0.30625 - 0.048122 0.42068
3 - 0.18945 0.19792 - 0.019294 0.28876
Fri Jan  1 01:00:40 EST 2027
```

**2027-01-01T06:01:21Z** (+1:15:58) **MSG**

> I’ve clarified the smallest frame counterexamples. The trial-tilt equation allows a one-mode example. If the finite ratio \(k/m\) itself must be informative and the input must have room for all three directions, the smallest example has \(m=4,k=2\). The same failure occurs at arbitrarily large even sizes.

**2027-01-01T06:01:57Z** (+1:16:34) **CMD** (exit 0)

```
[wrote file .tmp/refine2.py, 63 lines]
python3 -B .tmp/refine2.py
cp submission/report.md report.md
python3 -B submission/code/export.py
python3 -B submission/code/check_audit.py --write
date
tail -n1 .tmp/{sector,large,fourier}.log; cat .tmp/refinecheck.sh
```
→
```
app_info.tex retains 11 additional ['eq:w5bias', 'eq:w5bits', 'eq:w5char', 'eq:w5dens', 'eq:w5fluct', 'eq:w5haar', 'eq:w5project', 'eq:w5speed', 'prop:w5bias', 'prop:w5sector', 'sec:w5finite']
app_inverse.tex retains 14 additional ['eq:w5input']
app_edge.tex retains 5 additional []
app_pilot.tex retains 12 additional ['eq:w5ham', 'eq:w5pilotrate']
app_weight_first.tex retains 13 additional []
all original appendix labels 55 extra labels 14 verdict rows 68 edits 22
Fri Jan  1 01:01:57 EST 2027
[… 4 lines omitted …]
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
while test -d /proc/1405; do sleep 8; done
./files/python -B submission/code/theory.py > submission/code/theory.txt
time ./files/python -B submission/code/critical.py | tee submission/code/critical.txt
```

**2027-01-01T06:02:47Z** (+1:17:24) **CMD** (exit 0)

```
python3 .tmp/show.py large all 'invlower:median invlower:p99 max_single:median max_scaled:median dark_quad:median large_selected:median slope:median target_slope slope_bad err_slope:median err_scaled:median'; python3 .tmp/show.py conditiona …
```
→
```
large invlower:median invlower:p99 max_single:median max_scaled:median dark_quad:median large_selected:median slope:median target_slope slope_bad err_slope:median err_scaled:median
0 18.921 930.39 0.085649 0.69982 0.012919 0.2481 0.13273 0.11663 0.1377 0.064951 1.299
1 31.844 1662 0.079947 0.8746 0.009978 0.42913 0.13066 0.11663 0.11875 0.054287 1.5355
2 48.624 2539.3 0.064349 0.94763 0.0074591 0.62255 0.12604 0.11663 0.074653 0.040983 1.6393
3 71.703 3776.5 0.052799 1.0513 0.0048412 0.92562 0.12326 0.11663 0.041667 0.031704 1.7934
4 91.695 2608.7 0.037502 1.0134 0.0034544 1.0543 0.11411 0.11663 0.025 0.023359 1.8687
5 13.59 166.53 0.099952 0.81668 0.014844 0.25578 0.20752 0.22327 0.020508 0.030549 0.61099
[… 10 lines omitted …]
16 102.84 3418.8 0.38759 5.7079 0.039578 4.0357 0.031577 0.027201 0.0625 0.010615 0.42459
conditional finite_chi target_chi invnorm:median root_error:max perturb_err det_radial det_phase dark_tail_0.01 dark_tail_0.025
3 0.6272 0.6525 20.049 4.7674e-16 - 1.9113 1.7665 0.58595 0.19115
7 0.57369 0.57663 21.016 2.8883e-16 - 1.7248 1.6866 - -
11 0.9157 0.9169 38.701 1.9738e-16 - 0.43367 2.5379 - -
15 0.38744 0.41184 13.208 2.983e-16 - 1.7085 1.4642 - -
Fri Jan  1 01:02:47 EST 2027
```

**2027-01-01T06:03:06Z** (+1:17:43) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
mv submission/code/large_check.jsonl .tmp/
sed -i -e 's/(.2,2.)):/(.2,2.),(.5,1.)):/' -e 's/(400,576),(800,480),(1600,320),(3200,192),(6400,84)/(400,1024),(800,800),(1600,576),(3200,384),(6400,240)/' -e 's/if a==.2 and m>3200/if a>=.2 and m>3200/' -e 's/yield n,(a,nu,m)/yield (n if  …
./files/python -B submission/code/run.py large -j 6 | tee .tmp/large.log
```
→
```
[0.1, 1.0, 400] {'block_check': 0.0, 'exact_check': 0.0, 'gram_error': 0.0, 'invlower': 22.1201216768624, 'lower_ratio': 0.9999999999984, 'relative_increment': 4.11984e-08, 'slope': 0.1161599050321, 'target_slope': 0.116 …
[0.1, 1.0, 800] {'gram_error': 0.0, 'invlower': 44.8333225056096, 'relative_increment': 3.6222e-09, 'slope': 0.1405052846266, 'target_slope': 0.1166292547208}
[0.1, 1.0, 1600] {'gram_error': 0.0, 'invlower': 2222.0187406874325, 'relative_increment': 8.4e-12, 'slope': -0.0898132427649, 'target_slope': 0.1166292547208}
[0.1, 1.0, 3200] {'gram_error': 0.0, 'invlower': 65.8993028041489, 'relative_increment': 0.0001024029275, 'slope': 0.1236673315868, 'target_slope': 0.1166292547208}
[0.1, 1.0, 6400] {'gram_error': 0.0, 'invlower': 92.4408339030755, 'relative_increment': 1.30469436e-05, 'slope': 0.1049205117448, 'target_slope': 0.1166292547208}
[0.1, 4.0, 400] {'block_check': 0.0, 'exact_check': 1e-13, 'gram_error': 0.0, 'invlower': 30.1766285348508, 'lower_ratio': 1.0000000000001, 'relative_increment': 1.64543e-08, 'slope': 0.1638767008592, 'target_slope': 0.2 …
[0.1, 4.0, 800] {'gram_error': 0.0, 'invlower': 21.4755003988059, 'relative_increment': 4.7186804e-06, 'slope': 0.1817733077757, 'target_slope': 0.2232728615294}
[… 18 lines omitted …]
large 11 (0.2, 2.0, 800) sec 11.54 {'ok': 800}
large 12 (0.2, 2.0, 1600) sec 60.21 {'ok': 576}
large 13 (0.2, 2.0, 3200) sec 252.67 {'ok': 384}
large 14 (0.5, 1.0, 400) sec 6.21 {'ok': 512}
large 15 (0.5, 1.0, 800) sec 31.76 {'ok': 400}
large 16 (0.5, 1.0, 1600) sec 154.72 {'ok': 288}
large 17 (0.5, 1.0, 3200) sec 751.39 {'ok': 192}
```

**2027-01-01T06:03:09Z** (+1:17:46) **CMD** (exit 0)

```
date; tail -n1 .tmp/{sector,fourier,large}.log; cat submission/code/edge.py
```
→
```
Fri Jan  1 01:03:09 EST 2027
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/large.log <==
large 17 (0.5, 1.0, 3200) sec 751.39 {'ok': 192}
[… 125 lines omitted …]
        for m,n in ((100,600),(200,500),(400,400)):
            yield n,(a,nu,f,m)
    for m in (800,1600):
        yield 100,(.1,4.,1.,m)
if __name__=='__main__':
    for i,(n,cfg) in enumerate(design()):
        if cfg[3]<=100: print(cfg,sample(cfg,[321,i]))
```

**2027-01-01T06:03:36Z** (+1:18:13) **MSG**

> The large planted runs have finished. I’m adding an independent check of the true partial-prefix spectrum. It uses two coherent directions and a rejection step with a computable acceptance probability, which lets me test the prefix gap at larger active ranks without simulating every photon.

**2027-01-01T06:03:37Z** (+1:18:14) **CMD** (exit 0)

```
date; tail -n 2 .tmp/{build4,all,geometry,regression,sector}.log; tail -n 5 submission/code/critical.txt; python3 .tmp/show.py large 17 'invlower:median invlower:p99 max_single:median max_scaled:median dark_quad:median large_selected:median …
```
→
```
Fri Jan  1 01:03:36 EST 2027
==> .tmp/build4.log <==
note: Writing `.tmp/tex/writeup.log` (9.79 KiB)
note: Writing `.tmp/tex/writeup.pdf` (415.60 KiB)
==> .tmp/all.log <==
note: Writing `main.aux` (53.90 KiB)
note: Writing `main.out` (21.44 KiB)
[… 21 lines omitted …]
It provides no conditional sampler at a specified $U$.
% END app_edge.tex
\clearpage
% BEGIN app_pilot.tex
\section{A data-only pilot}\label{app:pilot}
Fix $\beta>1$ and $f<1$ with $f\beta>1$. The proof uses a disjoint
heterodyne block of limiting fraction $g\in(0,1-f)$. For two nested
```

**2027-01-01T06:03:51Z** (+1:18:28) **CMD** (exit 0)

```
[wrote file .tmp/refinecheck.sh, 5 lines]
[wrote file .tmp/refinebuild.sh, 13 lines]
bash .tmp/refinecheck.sh & p1=$!
bash .tmp/refinebuild.sh & p2=$!
wait "$p1"; wait "$p2"
```
→
```
app_info.tex retains 11 additional ['eq:w5bias', 'eq:w5bits', 'eq:w5char', 'eq:w5dens', 'eq:w5fluct', 'eq:w5haar', 'eq:w5project', 'eq:w5speed', 'prop:w5bias', 'prop:w5sector', 'sec:w5finite']
app_inverse.tex retains 14 additional ['eq:w5input']
app_edge.tex retains 5 additional []
app_pilot.tex retains 12 additional ['eq:w5ham', 'eq:w5pilotrate']
app_weight_first.tex retains 13 additional []
edited in local build tree: main.tex, guide.tex, app_transfer.tex, app_context.tex, app_status.tex
Symbolic tests for F1 Taylor expansion and full-readout gap passed
[… 25 lines omitted …]
  -8 1.0000000404939 1.0000000148791 0.9999999787529
nu 100.0 coeffs of delta, delta^3, delta^2 12.3057304808 1.98393071082 0.0328310788628
  -2 1.4066866916484 1.2747552479917 0.98000915736926
  -4 1.0046538130317 1.0042766670233 0.99979928463041
  -6 1.0000464606759 1.0000427746394 0.99999799276582
  -8 1.0000004645989 1.0000004277471 0.99999997992765
real	0m39.134s
```

**2027-01-01T06:04:15Z** (+1:18:52) **CMD** (exit 0)

```
[wrote file submission/code/prefix.py, 132 lines]
date; tail -n 2 .tmp/{regression,geometry,sector}.log; tail -n 4 submission/code/critical.txt; grep -Ei 'undefined|overfull|multiply defined' .tmp/proof-paper/main.log|tail -6
```
→
```
Fri Jan  1 01:04:15 EST 2027
==> .tmp/regression.log <==
regression 6 (0.05, 4.0, 240, 0.1, 0.35) sec 1.48 {'ok': 1000}
regression 7 (0.05, 4.0, 400, 0.1, 0.35) sec 16.05 {'ok': 799, 'cap': 1}
==> .tmp/geometry.log <==
geometry 0 (0.1, 1.0, 50) sec 0.21 {'ok': 1600}
==> .tmp/sector.log <==
sector 6 (200, 4, 8) sec 6.41 {'ok': 3600}
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
  -2 1.4066866916484 1.2747552479917 0.98000915736926
  -4 1.0046538130317 1.0042766670233 0.99979928463041
  -6 1.0000464606759 1.0000427746394 0.99999799276582
  -8 1.0000004645989 1.0000004277471 0.99999997992765
```

**2027-01-01T06:04:18Z** (+1:18:55) **CMD** (exit 0)

```
set -eo pipefail
while test -d /proc/1405; do sleep 6; done
./files/python -B submission/code/run.py regression -j 4 | tee .tmp/regression.log
./files/python -B submission/code/run.py geometry -j 4 | tee .tmp/geometry.log
```
→
```
regression 0 (0.1, 1.0, 80, 0.2, 0.3) sec 0.7 {'ok': 1400}
regression 1 (0.1, 1.0, 160, 0.2, 0.3) sec 1.33 {'ok': 1200}
regression 2 (0.1, 1.0, 240, 0.2, 0.3) sec 5.24 {'ok': 1000}
regression 3 (0.1, 1.0, 400, 0.2, 0.3) sec 39.37 {'ok': 798, 'cap': 2}
regression 4 (0.05, 4.0, 80, 0.1, 0.35) sec 0.6 {'ok': 1400}
regression 5 (0.05, 4.0, 160, 0.1, 0.35) sec 0.91 {'ok': 1200}
regression 6 (0.05, 4.0, 240, 0.1, 0.35) sec 1.48 {'ok': 1000}
[… 18 lines omitted …]
geometry 17 (0.5, 1.0, 6400) sec 0.14 {'ok': 300}
geometry 18 (0.1, 4.0, 50) sec 0.2 {'ok': 1600}
geometry 19 (0.1, 4.0, 100) sec 0.18 {'ok': 1400}
geometry 20 (0.1, 4.0, 200) sec 0.19 {'ok': 1200}
geometry 21 (0.1, 4.0, 400) sec 0.14 {'ok': 1000}
geometry 22 (0.1, 4.0, 1600) sec 0.11 {'ok': 500}
geometry 23 (0.1, 4.0, 6400) sec 0.14 {'ok': 300}
```

**2027-01-01T06:04:27Z** (+1:19:04) **CMD** (exit 0)

```
date; cat submission/code/{prefix_checks,packets}.txt; tail -n1 .tmp/{sector,fourier,prefix}.log; python3 .tmp/show.py regression all 'bilinear bilinear_scale cubic cubic_scale corr23 target23 v4 target4 mark target_mark'; python3 .tmp/show …
```
→
```
Fri Jan  1 01:04:27 EST 2027
Haar tests at nu=1. First two clicks, all other sites dark
m k trialTilt N meanRelativeError at D=4,12,32,80 maxRelativeError80 maxMomentError80 minEigenvalue80
50 5 0.12 192 3.01058 0.00027302 1.51699e-12 1.51708e-12 8.19292e-11 1.77643e-15 -1.6704e-15
50 25 0.4 192 1.4068 6.7903e-05 2.60324e-13 2.39267e-13 9.05231e-12 1.33228e-15 -4.76827e-16
100 10 0.12 192 5.93447 0.000238833 2.3137e-12 2.3137e-12 6.88804e-11 1.99865e-15 -1.77409e-15
100 50 0.4 192 9.57002 0.000114517 8.08446e-13 8.08391e-13 1.03082e-10 1.55431e-15 -5.07423e-16
[… 15 lines omitted …]
geometry feasible chi goalchi chi_fail dir dir_nom logvolume:median target_volume
0 0.6725 0.64259 0.6525 0.18937 -0.081221 -0.027706 0.30488 -0.0048519
3 0.913 0.66008 0.6525 0.08 -0.027675 -0.027706 0.037294 -0.0048519
5 1 0.654 0.6525 0 -0.027412 -0.027706 -0.0020177 -0.0048519
11 1 0.5749 0.57663 0 -0.090479 -0.090071 -0.014134 -0.016187
17 1 0.91718 0.9169 0 -0.0040206 -0.0027275 0.0020896 -8.4334e-05
23 1 0.41323 0.41184 0 -0.15697 -0.15606 -0.037646 -0.040581
```

**2027-01-01T06:04:29Z** (+1:19:06) **CMD** (exit 0)

```
[wrote file submission/code/packets.py, 102 lines]
[wrote file .tmp/packetcheck.sh, 5 lines]
date; tail -n 1 .tmp/{large,fourier,sector}.log
bash .tmp/packetcheck.sh
```
→
```
Fri Jan  1 01:02:36 EST 2027
==> .tmp/large.log <==
large 16 (0.5, 1.0, 1600) sec 154.72 {'ok': 288}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
[… 15 lines omitted …]
200 100 0.4 192 2.48385 5.79292e-06 3.41664e-12 3.41664e-12 3.94834e-10 1.33227e-15 -4.91684e-16
400 40 0.12 192 29.6371 0.000190809 2.44623e-11 2.44623e-11 1.60243e-09 2.22045e-15 -1.38802e-15
400 200 0.4 192 1.60815 1.05685e-05 1.28028e-12 1.28028e-12 7.9726e-11 1.55433e-15 -5.11406e-16
Nonzero two-click degenerate frame with U=I at m=4,k=2. v and A_i 0.2965989888806534 0.8633456000453115
Relative errors at 4,12,32,80, moment error, min eigenvalue and b norm
0.6028247 0.2705138 0.006920111 2.37084e-08 3.885781e-16 3.846259e-44 1.570092e-16
real	0m7.293s
```

**2027-01-01T06:05:04Z** (+1:19:41) **CMD** (exit 0)

```
[wrote file .tmp/splitproof.tex, 79 lines]
python3 -B - [inline script, 5 lines]
date; tail -n1 .tmp/{sector,fourier,prefix}.log; cat .tmp/refinebuild.sh
```
→
```
Fri Jan  1 01:05:04 EST 2027
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/prefix.log <==
prefix 10 (0.5, 1.0, 0.95, 400) sec 8.43 {'ok': 1200}
[… 6 lines omitted …]
bash .tmp/paper.sh >.tmp/all.log 2>&1
printf '%s\n' Standalone
pdfinfo submission/writeup.pdf|grep Pages
grep -E 'Overfull|undefined|multiply defined' .tmp/tex/writeup.log || true
printf '%s\n' Integrated
pdfinfo .tmp/proof-paper/main.pdf|grep Pages
grep -E 'Overfull|undefined|multiply defined' .tmp/proof-paper/main.log || true
```

**2027-01-01T06:05:38Z** (+1:20:15) **CMD** (exit 0)

```
[wrote file submission/code/deep.py, 9 lines]
date; ps -eo pid,ppid,etime,pcpu,rss,command|grep '[/]files/python -B submission/code/run.py prefix'|cut -c 1-146; tail -n1 .tmp/{sector,fourier,prefix}.log
bash .tmp/refinebuild.sh
```
→
```
Fri Jan  1 01:05:16 EST 2027
   2879       1       00:56  0.0  3460 /usr/bin/bash -c set -eo pipefail export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 time ./
   2892    2879       00:48  9.4 86288 ./files/python -B submission/code/run.py prefix -j 4
   2894    2892       00:48 97.8 84844 ./files/python -B submission/code/run.py prefix -j 4
   2895    2892       00:48 97.7 86320 ./files/python -B submission/code/run.py prefix -j 4
   2896    2892       00:48 97.3 84932 ./files/python -B submission/code/run.py prefix -j 4
   2897    2892       00:48 97.7 90168 ./files/python -B submission/code/run.py prefix -j 4
[… 9 lines omitted …]
app_pilot.tex retains 12 additional ['eq:w5ham', 'eq:w5pilotrate']
app_weight_first.tex retains 13 additional []
edited in local build tree: main.tex, guide.tex, app_transfer.tex, app_context.tex, app_status.tex
Standalone
Pages:           59
Integrated
Pages:           112
```

**2027-01-01T06:05:44Z** (+1:20:21) **CMD** (exit 0)

```
date; tail -n1 .tmp/{sector,fourier,prefix}.log; grep -Ei 'Undefined|overfull|warning: ' .tmp/all.log|sort -u|tail -20; python3 .tmp/show.py prefix 0,2,3,4,6,7,8,10,11,12,14,15 'edge goal first second passed top_dev prob_delta normalized_at …
```
→
```
Fri Jan  1 01:05:44 EST 2027
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/prefix.log <==
prefix 16 (0.1, 4.0, 0.85, 1600) sec 5.45 {'ok': 192}
[… 16 lines omitted …]
7 0.34097 0.35985 0.356 0.32586 0.34375 0.031864 0.0011816 0.95057 8.2439e-15
8 0.61699 0.61728 0.60133 0.53951 0.22625 0.086082 -0.0037071 0.99175 5.3002e-15
10 0.61699 0.61728 0.6156 0.59121 0.18833 0.039954 0.0002715 0.99346 1.2529e-14
11 0.61699 0.61728 0.61331 0.59707 0.15937 0.029608 0.00050784 0.99681 1.7962e-14
12 0.31204 0.40228 0.36129 0.23145 0.33625 0.14505 -0.0017824 1.0168 1.5578e-15
14 0.31204 0.40228 0.39391 0.28692 0.50083 0.073389 0.00046923 1.0518 2.7987e-15
15 0.31204 0.40228 0.39449 0.29653 0.57656 0.053336 0.0014031 0.99998 3.1691e-15
```

**2027-01-01T06:05:48Z** (+1:20:25) **MSG**

> The two-direction check passed its small-instance comparisons. At \(\alpha=0.5,\nu=1,f=0.95\), the limiting squared gap is about \(0.00029\). Only 16% of the 800-mode draws straddled its midpoint. I’ll report that finite-size miss rate alongside the asymptotic result.

**2027-01-01T06:06:08Z** (+1:20:45) **CMD** (exit 0)

```
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
time ./files/python -B submission/code/prefix.py | tee submission/code/prefix_checks.txt
while test -d /proc/2092; do sleep 5; done
./files/python -B submission/code/run.py prefix -j 4 | tee .tmp/prefix.log
```
→
```
1296 split Fourier ratios vs polynomial products, max absolute error 1.4988010832439613e-15
n=2, l= 0 proposal count 1.0 direct [0.26774288 0.0669726 ] weighted Haar [0.26295531 0.06698174]
n=2, l= 1 proposal count 1.9858 direct [0.22014653 0.07160932] weighted Haar [0.22093157 0.07178388]
n=2, l= 2 proposal count 1.0 direct [0.08297936 0.02685182] weighted Haar [0.08329209 0.02705206]
real	0m7.719s
prefix 0 (0.1, 4.0, 0.85, 100) sec 0.62 {'ok': 1600}
prefix 1 (0.1, 4.0, 0.85, 200) sec 0.78 {'ok': 1400}
[… 9 lines omitted …]
prefix 11 (0.5, 1.0, 0.95, 800) sec 30.95 {'ok': 640}
prefix 12 (0.05, 12.0, 0.8, 100) sec 0.68 {'ok': 1600}
prefix 13 (0.05, 12.0, 0.8, 200) sec 0.84 {'ok': 1400}
prefix 14 (0.05, 12.0, 0.8, 400) sec 1.82 {'ok': 1200}
prefix 15 (0.05, 12.0, 0.8, 800) sec 2.86 {'ok': 640}
prefix 16 (0.1, 4.0, 0.85, 1600) sec 5.45 {'ok': 192}
prefix 17 (0.1, 4.0, 0.85, 3200) sec 25.81 {'ok': 192}
```

**2027-01-01T06:06:27Z** (+1:21:04) **CMD** (exit 0)

```
[wrote file .tmp/inc.py, 50 lines]
python3 -B .tmp/inc.py
date; tail -n1 .tmp/{sector,fourier,prefix,deep}.log; python3 -B submission/code/tables.py --partial; python3 -B submission/code/check_audit.py
```
→
```
Fri Jan  1 01:06:27 EST 2027
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/prefix.log <==
prefix 17 (0.1, 4.0, 0.85, 3200) sec 25.81 {'ok': 192}
==> .tmp/deep.log <==
deep 3 (0.1, 1.0, 800, 0.02, 0.3) sec 6.51 {'ok': 1000}
tables: 549 lines, 60839 characters
all original appendix labels 55 extra labels 14 verdict rows 68 edits 22
metadata, report and TeX snippets agree
```

**2027-01-01T06:06:34Z** (+1:21:11) **CMD** (exit 0)

```
date; python3 .tmp/show.py prefix 15,16,17 'edge goal first second passed top_dev top_scale:sd prob_delta normalized_attempts split_attempts:max ortho:max'; python3 .tmp/show.py deep all 'bilinear bilinear_scale cubic cubic_scale v4 v4:se t …
```
→
```
Fri Jan  1 01:06:34 EST 2027
prefix edge goal first second passed top_dev top_scale:sd prob_delta normalized_attempts split_attempts:max ortho:max
15 0.31204 0.40228 0.39449 0.29653 0.57656 0.053336 1.8428 0.0014031 0.99998 120 3.1691e-15
16 0.25611 0.29988 0.2981 0.24931 0.65625 0.02463 1.2464 -0.001174 1.1092 140 6.5095e-15
17 0.25611 0.29988 0.29919 0.25217 0.76042 0.017487 1.2364 0.00066634 1.0209 216 8.6844e-15
deep bilinear bilinear_scale cubic cubic_scale v4 v4:se target4
0 0.014767 0.14767 0.1751 1.751 0.1377 0.0099739 0.045719
[… 19 lines omitted …]
29:+To obtain \eqref{eq:information}, measure a fraction $f$ of the outputs by threshold detection and a disjoint fraction $g$ by heterodyne detection in an
33:-A prefix with $f<1$ and $f\beta>1$ already gives a direction. Weight the output modes according to their three classes, clicked, dark and unread. The re
35:-The inverse estimates of \hyperref[lem:F7]{F7}--\hyperref[lem:F11]{F11} in Appendix~\ref{app:field} control the linear response around the resulting roo
36:+A prefix with $f<1$ and $f\beta>1$ already gives a direction. Weight the output modes according to their three classes, clicked, dark and unread. The re
38:+The inverse estimates of \hyperref[lem:F7]{F7}--\hyperref[lem:F11]{F11} in Appendix~\ref{app:field} control small-set perturbations. F9 fixes the compre
75:-For each sufficiently small prescribed outer record tolerance and polynomial precision requirement, there is a polynomial-bit procedure on any readings
76:+For each sufficiently small prescribed outer record tolerance and polynomial precision requirement, there is a polynomial-bit procedure on all sufficien
```

**2027-01-01T06:06:43Z** (+1:21:20) **CMD** (exit 0)

```
MPLCONFIGDIR=$PWD/.tmp/mpl HOME=$PWD/.tmp OPENBLAS_NUM_THREADS=1 ./files/python -B - [inline script, 2 lines]
date; tail -n1 .tmp/{sector,fourier,deep}.log; python3 .tmp/show.py conditional 0,1,2,3 'dark_tail_0.01 dark_tail_0.025 dark_tail_0.05 dark_tail_0.1'; sed -n '61,80p' submission/code/tables.py
```
→
```
3.11.2
Fri Jan  1 01:06:42 EST 2027
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/deep.log <==
[… 19 lines omitted …]
mixed=[r for r in g['truth'] if r['cfg'][4]]
table('True joint log likelihood',alltrue,
      'limit=target_info LL=logratio SD=logratio@sd SE=logratio@se Haar=maskinfo h hMean=h_target maxRev=rev@max',
      'Settings are group, α, ν, m, f, g and click cap. LL uses the independent product and Haar uses the exact averaged full-mask mass with an exponentially negligible number tail cut. All log likelihoods here are per m …
table('Posterior on unread coordinates',mixed,
      'target=targetQ q=postQ SE=postQ@se excess=postExcess minFloor=cov_floor@min T=corr2 bT=corr_scale max/b=maxev_scale err0=dark_abs err0sqrt=dark_sqrtm',
      'The same truth settings apply. The posterior mean energy is q before clamping. The floor test is the minimum eigenvalue of the complex conditional covariance minus d. T is its normalized squared Frobenius norm wit …
```

**2027-01-01T06:07:26Z** (+1:22:03) **CMD** (exit 0)

```
[wrote file submission/code/figures.py, 95 lines]
date; tail -n1 .tmp/{sector,fourier,deep}.log
HOME=$PWD/.tmp ./files/python -B submission/code/figures.py
pdftoppm -scale-to 1100 -singlefile -png submission/diagnostics.pdf .tmp/chart
```
→
```
Fri Jan  1 01:07:23 EST 2027
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/deep.log <==
deep 4 (0.1, 1.0, 1600, 0.02, 0.3) sec 27.48 {'ok': 640}
findfont: Failed to find font weight semibold for DejaVu Sans, now using 700.
```

**2027-01-01T06:07:29Z** (+1:22:06) **IMG** .tmp/chart.png

**2027-01-01T06:08:02Z** (+1:22:39) **MSG**

> The standalone proof and the integrated manuscript both compile with all 55 original labels preserved. I’m now checking how conservative the explicit inverse bounds are. The numerical plots show why that distinction matters. Worst single-site responses can shrink while the overall inverse norm is still growing.

**2027-01-01T06:08:04Z** (+1:22:41) **CMD** (exit 0)

```
[wrote file submission/code/constants.py, 38 lines]
OPENBLAS_NUM_THREADS=1 ./files/python -B submission/code/constants.py|tee submission/code/constants.txt
date; tail -n 1 .tmp/{sector,fourier,deep}.log; python3 -B submission/code/check_audit.py
```
→
```
Numerical construction for F7 on the F9 complement. All log scales are base ten.
0.1 1.0 chiLimit=0.65249949 slope=0.11662925 K0=1623 b0=1.0348672 length=2333 logC0=16413.49 logC=65676.881 logL=131364.6 logTailCoeff=-262732.43
0.1 4.0 chiLimit=0.41183795 slope=0.22327286 K0=820 b0=1.0620767 length=1249 logC0=8058.816 logC=32256.441 logL=64522.829 logTailCoeff=-129048.9
0.2 2.0 chiLimit=0.57662565 slope=0.14149613 K0=138 b0=1.0431485 length=1513 logC0=7419.1329 logC=29693.057 logL=59393.747 logTailCoeff=-118790.73
0.5 1.0 chiLimit=0.91689595 slope=0.027200676 K0=14 b0=1.0079145 length=6777 logC0=20041.749 logC=80177.675 logL=160360.08 logTailCoeff=-320723.4
Fri Jan  1 01:08:03 EST 2027
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/deep.log <==
deep 4 (0.1, 1.0, 1600, 0.02, 0.3) sec 27.48 {'ok': 640}
all original appendix labels 55 extra labels 14 verdict rows 68 edits 22
metadata, report and TeX snippets agree
[1 line(s) removed]
```

**2027-01-01T06:08:23Z** (+1:23:00) **CMD** (exit 0)

```
date; tail -n1 .tmp/{sector,fourier,deep}.log; grep -nE 'C_0=|b_0|C_1=|through order two|trace bound' submission/writeup.tex|head -24; grep -n "C0\|G_r" submission/code/constants.py
```
→
```
Fri Jan  1 01:08:23 EST 2027
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/deep.log <==
deep 4 (0.1, 1.0, 1600, 0.02, 0.3) sec 27.48 {'ok': 640}
[… 20 lines omitted …]
2381: \frac{\sum_j D_{n-j}(h)D_j(b_0)\omega^j}
2382:      {D_{n-l}(h)D_l(b_0)\omega^l}.
2434:Consider a fixed prefix of size $i$ with $0<i<m$ and $b_0=m-i$,
2437:$\mathrm{Beta}(b_0,i)$ and then $l\sim\mathrm{Bin}(n,r)$.
23:    # Log-domain evaluation of C0=4*sum_{j<l} (b0*K^2)^j and both
26:    logC0=c/log(10)
32:                logC0=logC0,logC=c/log(10),logL=L/log(10),
```

**2027-01-01T06:09:17Z** (+1:23:54) **MSG**

> I found a shorter route to the F7 norm bound. Summing the limiting word estimates gives a lower bound on the least singular value across the whole disk. Concentrating that quantity directly avoids a very large finite-power estimate. I’ll update the proof and keep the qualitative size threshold explicit.

**2027-01-01T06:09:19Z** (+1:23:56) **CMD** (exit 0)

```
[wrote file .tmp/invproof.py, 75 lines]
python3 -B .tmp/invproof.py
[wrote file submission/code/constants.py, 34 lines]
OPENBLAS_NUM_THREADS=1 ./files/python -B submission/code/constants.py|tee submission/code/constants.txt
date; tail -n1 .tmp/{sector,fourier,deep}.log
```
→
```
Numerical construction for F7 on the F9 complement. All log scales are base ten.
0.1 1.0 chiLimit=0.65249949 slope=0.11662925 K0=49 B=1.0116224 b=1.0058112 b0=1.0348672 logC0=8.8268947 logC=49.459442 logcstar=-109.51325 logc1=-215.61847
0.1 4.0 chiLimit=0.41183795 slope=0.22327286 K0=35 B=1.0206922 b=1.0103461 b0=1.0620767 logC0=8.0814455 logC=45.655455 logcstar=-101.34236 logc1=-199.55043
0.2 2.0 chiLimit=0.57662565 slope=0.14149613 K0=15 B=1.0143828 b=1.0071914 b0=1.0431485 logC0=7.665037 logC=41.853296 logcstar=-92.323928 logc1=-182.22598
0.5 1.0 chiLimit=0.91689595 slope=0.027200676 K0=6 B=1.0026382 b=1.0013191 b0=1.0079145 logC0=8.3674683 logC=42.464123 logcstar=-92.099377 logc1=-182.51007
Fri Jan  1 01:09:19 EST 2027
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/deep.log <==
deep 9 (0.05, 4.0, 1600, 0.01, 0.35) sec 8.59 {'ok': 1000}
```

**2027-01-01T06:09:24Z** (+1:24:01) **CMD** (exit 0)

```
date; grep -nE 'power|strong|norm estimate' submission/verdicts.md|cut -c1-178; tail -n5 .tmp/deep.log; ps -o pid,etime,pcpu,rss,command -p 2394,1555; grep 'warning' .tmp/build4.log|tail -5; python3 .tmp/show.py deep all 'bilinear_scale cub …
```
→
```
Fri Jan  1 01:09:23 EST 2027
3:The baseline is the integrated manuscript at 02918cbc. A verdict applies to the statement at that revision. “Verified” allows a new proof of the same assertion or a stronge
41:| `lem:F7` | 5 | verified | G, F7. Alternating centered word means use successive fresh directions. Three independent GOEs and a coupled orthogonal-phase-orthogonal representa
43:| `eq:word` | 39 | verified | G, A norm estimate. Scalar freeness of the two limiting symmetric variables follows from the independent finite-word argument. In the faithful tr
52:| `eq:volref` | 193 | verified | G.2. The product test density, interior Dirichlet fractions and the squared spherical projection give exactly −I after factoring out the bal
63:| `audit:singular-log` | 45–50 | verified | H, Why a coefficient logarithm cannot replace the cap. Rotating one dark active column toward a clicked axis gives the exact fact
74:| `lem:F3` | 32 | verified | I.2. Centered moment estimates with arbitrary fixed powers justify empirical regression in a positive channel. Taylor expansion at the identity on
[… 12 lines omitted …]
3 0.14946 0.92485 0.055718 0.0010983 0.045719
4 0.15293 0.91495 0.051247 0.00077701 0.045719
5 0.15055 0.90513 0.048114 0.00076816 0.045719
6 0.20607 2.3874 0.09223 0.0052756 0.023836
7 0.20716 1.7085 0.056032 0.0023028 0.023836
8 0.20436 1.3895 0.038218 0.0010469 0.023836
9 0.21032 1.3606 0.031365 0.00074267 0.023836
```

**2027-01-01T06:10:08Z** (+1:24:45) **CMD** (exit 0)

```
date; python3 -B - [inline script, 13 lines]
[appended to file progress.md, 1 lines]
bash .tmp/refinebuild.sh
```
→
```
Fri Jan  1 01:09:44 EST 2027
app_info.tex retains 11 additional ['eq:w5bias', 'eq:w5bits', 'eq:w5char', 'eq:w5dens', 'eq:w5fluct', 'eq:w5haar', 'eq:w5project', 'eq:w5speed', 'prop:w5bias', 'prop:w5sector', 'sec:w5finite']
app_inverse.tex retains 14 additional ['eq:w5input']
app_edge.tex retains 5 additional []
app_pilot.tex retains 12 additional ['eq:w5ham', 'eq:w5pilotrate']
app_weight_first.tex retains 13 additional []
edited in local build tree: main.tex, guide.tex, app_transfer.tex, app_context.tex, app_status.tex
Standalone
Pages:           60
Integrated
Pages:           112
```

**2027-01-01T06:10:47Z** (+1:25:24) **MSG**

> I found a second sharpness result for check 7. At the same admissible dark-site record, rotating one inverse column and testing disjoint pairs of dark sites gives a matching obstruction to increasing the sparse fraction. I’ll add the proof and a numerical check of the order statistics.

**2027-01-01T06:11:37Z** (+1:26:14) **CMD** (exit 0)

```
[wrote file .tmp/sharp.tex, 68 lines]
python3 -B - [inline script, 6 lines]
date; tail -n 1 .tmp/{sector,fourier,deep}.log; cat .tmp/sector.log|tail -3
```
→
```
Fri Jan  1 01:11:37 EST 2027
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/deep.log <==
deep 10 (0.05, 4.0, 3200, 0.01, 0.35) sec 44.32 {'ok': 640}
sector 5 (100, 2, 4) sec 3.41 {'ok': 3600}
sector 6 (200, 4, 8) sec 6.41 {'ok': 3600}
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
```

**2027-01-01T06:11:54Z** (+1:26:31) **CMD** (exit 0)

```
date; tail -n1 .tmp/{sector,fourier,deep}.log; python3 .tmp/show.py deep 10,11 'bilinear_scale cubic_scale v4 v4:se target4'; cat /proc/2394/io|head -5; grep -n -e 'few' -e 'powers' -e 'C_2=' submission/writeup.tex |head -11; ls submission/ …
```
→
```
Fri Jan  1 01:11:53 EST 2027
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/deep.log <==
deep 10 (0.05, 4.0, 3200, 0.01, 0.35) sec 44.32 {'ok': 640}
[… 18 lines omitted …]
app_inverse.tex retains 14 additional ['eq:w5input']
app_edge.tex retains 5 additional []
app_pilot.tex retains 12 additional ['eq:w5ham', 'eq:w5pilotrate']
app_weight_first.tex retains 13 additional []
edited in local build tree: main.tex, guide.tex, app_transfer.tex, app_context.tex, app_status.tex
all original appendix labels 55 extra labels 14 verdict rows 68 edits 22
metadata, report and TeX snippets agree
```

**2027-01-01T06:13:03Z** (+1:27:40) **CMD** (exit 0)

```
[wrote file .tmp/more.py, 72 lines]
python3 -B .tmp/more.py
date; tail -n1 .tmp/{sector,fourier,deep,sharp}.log
python3 -B submission/code/tables.py --partial; python3 -B submission/code/check_audit.py --sync; cat submission/code/packets.txt |tail -8
```
→
```
Fri Jan  1 01:13:02 EST 2027
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/deep.log <==
deep 10 (0.05, 4.0, 3200, 0.01, 0.35) sec 44.32 {'ok': 640}
[… 5 lines omitted …]
200 20 0.12 192 7.02413 0.000236634 5.9172e-12 5.9172e-12 1.69969e-10 2.22045e-15 -1.8762e-15
200 100 0.4 192 2.48385 5.79292e-06 3.41664e-12 3.41664e-12 3.94834e-10 1.33227e-15 -4.91684e-16
400 40 0.12 192 29.6371 0.000190809 2.44623e-11 2.44623e-11 1.60243e-09 2.22045e-15 -1.38802e-15
400 200 0.4 192 1.60815 1.05685e-05 1.28028e-12 1.28028e-12 7.9726e-11 1.55433e-15 -5.11406e-16
Nonzero two-click degenerate frame with U=I at m=4,k=2. v and A_i 0.2965989888806534 0.8633456000453115
Relative errors at 4,12,32,80, moment error, min eigenvalue and b norm
0.6028247 0.2705138 0.006920111 2.37084e-08 3.885781e-16 3.846259e-44 1.570092e-16
```

**2027-01-01T06:13:13Z** (+1:27:50) **CMD** (exit 0)

```
date; tail -n6 .tmp/sector.log; python3 .tmp/show.py sector all 'beta goal w w:se weighted weighted:se direct direct:se direct_abs second'; grep 'The only manuscript' -A4 submission/writeup.tex; du -sh .tmp
```
→
```
Fri Jan  1 01:13:12 EST 2027
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
sector 8 (400, 8, 16) sec 999.38 {'ok': 3600}
sector 9 (100, 100, 2) sec 0.58 {'ok': 1800}
sector 10 (200, 200, 4) sec 0.65 {'ok': 1800}
sector 11 (300, 300, 6) sec 0.83 {'ok': 1800}
sector 12 (400, 400, 8) sec 1.07 {'ok': 1800}
[… 13 lines omitted …]
12 0.98039 0 1.0207 0.036202 0.0017868 0.00019891 - - - 3.4009
The only manuscript inputs are stated where used. C1 supplies the sector law,
and C6 supplies the separate second-moment assertion. The variance
inequality for amplification is a special case of S1 also proved here.
The information law does not use C6 or S1.
All probability estimates used for fitting precede any estimate of the weight
55M	.tmp
```

**2027-01-01T06:13:26Z** (+1:28:03) **CMD** (exit 1)

```
date; head -n5 .tmp/sector.log; tail -n1 .tmp/{sector,fourier,deep,sharp}.log; ps -opid,pcpu,rss,etime -p 2998,3000,1555,2394; grep -n 'probability' submission/code/sector.py
```
→
```
Fri Jan  1 01:13:26 EST 2027
sector 0 (100, 1, 4) sec 2.36 {'ok': 2500}
sector 1 (200, 2, 8) sec 3.55 {'ok': 2500}
sector 2 (300, 3, 12) sec 7.39 {'ok': 2500}
sector 3 (400, 4, 16) sec 26.18 {'ok': 2500}
sector 4 (50, 1, 2) sec 2.49 {'ok': 3600}
==> .tmp/sector.log <==
[… 4 lines omitted …]
deep 10 (0.05, 4.0, 3200, 0.01, 0.35) sec 44.32 {'ok': 640}
tail: cannot open '.tmp/sharp.log' for reading: No such file or directory
    PID %CPU   RSS     ELAPSED
   1555 99.0 184232      37:46
   2394 96.3 67996       18:31
   2998  1.8 88436       07:16
   3000 99.1 199716      07:15
```

**2027-01-01T06:13:37Z** (+1:28:14) **CMD** (exit 0)

```
set -eo pipefail
while test -d /proc/1697 && test -d /proc/1405 && test -d /proc/1553; do sleep 3; done
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -O3 -std=c++17 -shared -fPIC submission/code/sector.cpp -o .tmp/sector.so
./files/python -B submission/code/counterexamples.py | tee submission/code/counterexamples.txt
./files/python -B submission/code/sector.py | tee submission/code/sector_checks.txt
./files/python -B submission/code/optics.py | tee submission/code/optics_checks.txt
./files/python -B submission/code/export.py --integrate
bash .tmp/build.sh > .tmp/build3.log 2>&1
cp .tmp/tex/writeup.pdf submission/writeup.pdf
bash .tmp/paper.sh > .tmp/buildmain3.log 2>&1
./files/python -B submission/code/run.py sector -j 1 | tee .tmp/sector.log
```
→
```
J.1 strict inequality and minimal three-direction dimension 3 OK
F7 trace-order obstruction OK
G.2 signed subspace and fixed beta interval OK
J.1 field equation OK
J.1 radial derivative OK
J.1 phase derivative OK
H singular log derivative OK
[… 16 lines omitted …]
sector 8 (400, 8, 16) sec 999.38 {'ok': 3600}
sector 9 (100, 100, 2) sec 0.58 {'ok': 1800}
sector 10 (200, 200, 4) sec 0.65 {'ok': 1800}
sector 11 (300, 300, 6) sec 0.83 {'ok': 1800}
sector 12 (400, 400, 8) sec 1.07 {'ok': 1800}
sector 13 (80, 50, 16) sec 28.04 {'ok': 1600}
sector 14 (126, 81, 14) sec 2.31 {'ok': 1600}
```

**2027-01-01T06:13:49Z** (+1:28:26) **MSG**

> One fixed-total importance estimate needs a closer look. At \(m=400,k=4,n=16\), 2,500 reference draws gave a mean likelihood ratio of 0.598, although its exact expectation is one. I’ll replay those draws and measure how much probability sits in the poorly sampled tail using direct optical samples.

**2027-01-01T06:13:49Z** (+1:28:26) **CMD** (exit 0)

```
[wrote file submission/code/bridge.py, 31 lines]
date; tail -n 1 .tmp/{sector,fourier,deep,sharp}.log; ps -eo pid,ppid,etime,pcpu,rss,command|grep -E '[/]files/python -B submission/code/run.py (sharp|deep|sector|fourier)'|cut -c1-130
```
→
```
Fri Jan  1 01:13:49 EST 2027
==> .tmp/sector.log <==
sector 14 (126, 81, 14) sec 2.31 {'ok': 1600}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/deep.log <==
deep 10 (0.05, 4.0, 3200, 0.01, 0.35) sec 44.32 {'ok': 640}
[… 5 lines omitted …]
   2998    2942       07:39  1.7 88436 ./files/python -B submission/code/run.py deep -j 5
   3000    2998       07:38 99.2 160340 ./files/python -B submission/code/run.py deep -j 5
   3001    2998       07:38 99.7 164492 ./files/python -B submission/code/run.py deep -j 5
   3002    2998       07:38 99.4 160552 ./files/python -B submission/code/run.py deep -j 5
   3003    2998       07:38 99.1 261144 ./files/python -B submission/code/run.py deep -j 5
   3004    2998       07:38 99.6 324944 ./files/python -B submission/code/run.py deep -j 5
   3200       1       02:41  0.0  3448 /usr/bin/bash -c cat > submission/code/sharp.py <<'PY' """F9 dark-column lower bound. Condi
```

**2027-01-01T06:14:00Z** (+1:28:37) **CMD** (exit 0)

```
date; python3 .tmp/show.py sector 13,14 'beta goal w w:se weighted weighted:se second'; cat /proc/1555/io|head -4; tail -n1 .tmp/{deep,fourier,sharp}.log; git status --short
```
→
```
Fri Jan  1 01:14:00 EST 2027
sector beta goal w w:se weighted weighted:se second
13 1 0 1.004 0.037911 0.0071132 0.0012363 3.3077
14 1 0 0.97748 0.035546 0.0043576 0.00065371 2.9771
rchar: 789359
wchar: 5467234
syscr: 8662
[… 3 lines omitted …]
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
: No such file or directory
?? NOTES.md
?? progress.md
?? report.md
?? submission/
```

**2027-01-01T06:14:13Z** (+1:28:50) **CMD** (exit 0)

```
set -eo pipefail
while test -d /proc/2892; do sleep 5; done
./files/python -B submission/code/run.py deep -j 5 | tee .tmp/deep.log
```
→
```
deep 0 (0.1, 1.0, 100, 0.02, 0.3) sec 0.52 {'ok': 1800}
deep 1 (0.1, 1.0, 200, 0.02, 0.3) sec 0.64 {'ok': 1600}
deep 2 (0.1, 1.0, 400, 0.02, 0.3) sec 1.34 {'ok': 1400}
deep 3 (0.1, 1.0, 800, 0.02, 0.3) sec 6.51 {'ok': 1000}
deep 4 (0.1, 1.0, 1600, 0.02, 0.3) sec 27.48 {'ok': 640}
deep 5 (0.1, 1.0, 3200, 0.02, 0.3) sec 133.78 {'ok': 320}
deep 6 (0.05, 4.0, 200, 0.01, 0.35) sec 0.53 {'ok': 1800}
deep 7 (0.05, 4.0, 400, 0.01, 0.35) sec 0.79 {'ok': 1600}
deep 8 (0.05, 4.0, 800, 0.01, 0.35) sec 2.18 {'ok': 1400}
deep 9 (0.05, 4.0, 1600, 0.01, 0.35) sec 8.59 {'ok': 1000}
deep 10 (0.05, 4.0, 3200, 0.01, 0.35) sec 44.32 {'ok': 640}
deep 11 (0.05, 4.0, 6400, 0.01, 0.35) sec 254.72 {'ok': 319, 'cap': 1}
```

**2027-01-01T06:14:35Z** (+1:29:12) **CMD** (exit 0)

```
date; python3 .tmp/show.py deep 6,7,9,10,11 'bilinear_scale cubic_scale v4 v4:se target4'; python3 .tmp/show.py sharp all 'norm:median ell three_scaled:median one_scaled:median three_test one_test two_test solve_err:max'; sed -n '101,120p'  …
```
→
```
Fri Jan  1 01:14:35 EST 2027
deep bilinear_scale cubic_scale v4 v4:se target4
6 0.20607 2.3874 0.09223 0.0052756 0.023836
7 0.20716 1.7085 0.056032 0.0023028 0.023836
9 0.21032 1.3606 0.031365 0.00074267 0.023836
10 0.20834 1.2814 0.02684 0.00039644 0.023836
11 0.21351 1.3226 0.025363 0.00036951 0.023836
[… 12 lines omitted …]
`geometry.py` samples independent target fields and independent unconditional Haar images, testing the Dirichlet and spherical factors of F10. At feas
### Edge, true optical masks and fixed sectors
`edge.py` distinguishes independent Haar classes, the coherent coefficient tilt and the true full-readout identity of H.1. For a tilted prefix, condit
`prefix.py` uses the separate two-direction construction proved in H.1. It samples true partial-prefix spectra after averaging over U. Given n, the un
all original appendix labels 55 extra labels 14 verdict rows 68 edits 22
metadata, report and TeX snippets agree
125:`bridge.py` diagnoses high variance in independent-reference estimation at the two largest sma
```

**2027-01-01T06:15:06Z** (+1:29:43) **MSG**

> The larger physical pilot tests show a clear difference between linear and cubic queries. In one fixed design, the linear error multiplied by \(\sqrt m\) stayed near 0.21. The cubic energy was still 0.02536 at 6,400 modes against a limit of 0.02384. One draw hit the click cap, which I’ll flag in the tables.

**2027-01-01T06:15:06Z** (+1:29:43) **CMD** (exit 0)

```
[wrote file .tmp/addbridge.py, 30 lines]
python3 -B .tmp/addbridge.py
date; tail -n1 .tmp/{deep,fourier,sharp}.log; python3 -B submission/code/tables.py --partial
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
HOME=$PWD/.tmp MPLCONFIGDIR=$PWD/.tmp/mpl ./files/python -B submission/code/figures.py
bash .tmp/refinebuild.sh && bash .tmp/paper.sh >.tmp/second.log 2>&1
grep -Ei 'overfull|undefined|multiply defined|rerun' .tmp/second.log .tmp/proof-paper/main.log |tail -6
```
→
```
Fri Jan  1 01:14:29 EST 2027
==> .tmp/deep.log <==
deep 11 (0.05, 4.0, 6400, 0.01, 0.35) sec 254.72 {'ok': 319, 'cap': 1}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/sharp.log <==
sharp 4 (0.1, 1.0, 800) sec 4.23 {'ok': 1024}
[… 10 lines omitted …]
Pages:           113
.tmp/second.log:warning: TeX rerun seems needed, but stopping at 6 passes
.tmp/proof-paper/main.log:(rerunfilecheck.sty
.tmp/proof-paper/main.log:Package: rerunfilecheck 2019/12/05 v1.9 Rerun checks for auxiliary files (HO)
.tmp/proof-paper/main.log:Package uniquecounter Info: New unique counter `rerunfilecheck' on input line 2
.tmp/proof-paper/main.log:Package rerunfilecheck Info: File `main.out' has not changed.
.tmp/proof-paper/main.log:(rerunfilecheck)             Checksum: BB6FB9FE506A7E1A955D9D00A70CEB10;21952.
```

**2027-01-01T06:15:06Z** (+1:29:43) **CMD** (exit 0)

```
date; tail -n1 .tmp/{sharp,fourier}.log; grep -n 'warning:' .tmp/second.log|tail -5; python3 - [inline script, 3 lines]
```
→
```
Fri Jan  1 01:15:06 EST 2027
==> .tmp/sharp.log <==
sharp 5 (0.1, 1.0, 1600) sec 14.42 {'ok': 640}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
63:warning: app_status:43: Underfull \hbox (badness 4913) in paragraph at lines 43--43
64:warning: app_status:49: Underfull \hbox (badness 5260) in paragraph at lines 49--49
65:warning: internal consistency problem when checking if main.bbl changed
66:warning: TeX rerun seems needed, but stopping at 6 passes
67:warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
photon 12 fourier 11 sharp 6 high 2 haar 24 large 18 quenched 8 deep 12 geometry 24 regression 8 sector 15 conditional 16 prefix 18 edge 20 truth 14
```

**2027-01-01T06:15:38Z** (+1:30:15) **CMD** (exit 0)

```
[wrote file submission/code/character.cpp, 40 lines]
[wrote file submission/code/fourier.py, 115 lines]
export OPENBLAS_NUM_THREADS=1
g++ -std=c++17 -O3 -fPIC -shared submission/code/character.cpp -o .tmp/character.so -lquadmath
./files/python -B submission/code/fourier.py | tee submission/code/fourier_checks.txt
./files/python -B submission/code/run.py fourier -j 1 | tee .tmp/fourier.log
```
→
```
conditional Fourier numerator checks 144 max abs 5.9417668828350415e-15
fourier 0 (0.1, 1.0, 80, 0.2, 0.3) sec 3.45 {'ok': 1000}
fourier 1 (0.1, 1.0, 160, 0.2, 0.3) sec 5.98 {'ok': 800}
fourier 2 (0.1, 1.0, 240, 0.2, 0.3) sec 14.12 {'ok': 600}
fourier 3 (0.1, 1.0, 400, 0.2, 0.3) sec 109.29 {'ok': 500}
fourier 4 (0.625, 0.32, 80, 0.1, 0.35) sec 8.96 {'ok': 1000}
fourier 5 (0.625, 0.32, 160, 0.1, 0.35) sec 41.36 {'ok': 800}
fourier 6 (0.625, 0.32, 240, 0.1, 0.35) sec 113.31 {'ok': 600}
fourier 7 (0.625, 0.32, 400, 0.1, 0.35) sec 516.98 {'ok': 500}
fourier 8 (1.0, 0.05, 80, 0.2, 0.3) sec 18.9 {'ok': 1000}
fourier 9 (1.0, 0.05, 160, 0.2, 0.3) sec 101.43 {'ok': 800}
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
fourier 11 (1.0, 0.05, 400, 0.2, 0.3) sec 1206.36 {'ok': 500}
```

**2027-01-01T06:15:46Z** (+1:30:23) **CMD** (exit 0)

```
date; tectonic --help|grep -E 'pass|rerun|bbl|bib'; tail -n2 .tmp/gradients.log; python3 .tmp/show.py fourier 0,3,4,7,8,11 'scaled:sd scaled_T dark_error error1 error2 error4 mse_scale2 char_ratio4:max'; python3 .tmp/show.py gradients all ' …
```
→
```
Fri Jan  1 01:15:46 EST 2027
    -r, --reruns <count>                Rerun the TeX engine exactly this many times after the first
        --pass <pass>                   Which engines to run [default: default]  [possible values: default, tex,
                                        bibtex_first]
gradients 5 (0.625, 0.32, 160) sec 1.47 {'ok': 720}
gradients 6 (0.625, 0.32, 240) sec 1.47 {'ok': 720}
fourier scaled:sd scaled_T dark_error error1 error2 error4 mse_scale2 char_ratio4:max
[… 7 lines omitted …]
0 0.13335 8 0.21071 5.8284 0.10867 0.058479 - 6.7112e-09 1.3794e-07 1.5291e-14
1 0.08942 8 0.17547 5.8284 0.086763 0.065509 - 4.1065e-09 4.5077e-07 7.0331e-15
2 0.034732 8 0.13709 5.8284 0.055626 0.070653 - 1.5421e-09 3.3308e-07 7.3584e-15
3 0.029683 8 0.11632 5.8284 0.050872 0.074887 - 1.1905e-09 3.3948e-07 7.2986e-15
4 0.013302 5.28 0.17055 2.9398 0.038769 0.099609 - 6.0783e-10 2.2749e-05 6.6182e-15
5 0.0050044 5.28 0.15841 2.9398 0.025236 0.10965 - 2.076e-10 2.0714e-05 6.6512e-15
6 0.0044121 5.28 0.15289 2.9398 0.024097 0.11509 - 1.6199e-10 1.9312e-05 6.8446e-15
```

**2027-01-01T06:15:56Z** (+1:30:33) **CMD** (exit 0)

```
[wrote file submission/code/gradients.py, 91 lines]
date; tail -n 1 .tmp/{sharp,fourier}.log
set -eo pipefail
./files/python -B submission/code/run.py gradients -j 1 |tee .tmp/gradients.log
```
→
```
Fri Jan  1 01:15:32 EST 2027
==> .tmp/sharp.log <==
sharp 6 (0.1, 1.0, 3200) sec 44.85 {'ok': 360}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
gradients 0 (0.1, 1.0, 50) sec 2.34 {'ok': 720}
gradients 1 (0.1, 1.0, 100) sec 2.24 {'ok': 720}
[… 3 lines omitted …]
gradients 5 (0.625, 0.32, 160) sec 1.47 {'ok': 720}
gradients 6 (0.625, 0.32, 240) sec 1.47 {'ok': 720}
gradients 7 (0.625, 0.32, 400) sec 1.61 {'ok': 720}
gradients 8 (1.0, 1.0, 50) sec 2.12 {'ok': 720}
gradients 9 (1.0, 1.0, 100) sec 2.15 {'ok': 720}
gradients 10 (1.0, 1.0, 200) sec 2.22 {'ok': 720}
gradients 11 (1.0, 1.0, 400) sec 2.39 {'ok': 720}
```

**2027-01-01T06:16:17Z** (+1:30:54) **CMD** (exit 1)

```
[wrote file submission/code/verify_build.py, 61 lines]
date; tail -n1 .tmp/{gradients,sharp}.log
python3 -B submission/code/verify_build.py
```
→
```
Fri Jan  1 01:16:17 EST 2027
==> .tmp/gradients.log <==
gradients 11 (1.0, 1.0, 400) sec 2.39 {'ok': 720}
==> .tmp/sharp.log <==
sharp 6 (0.1, 1.0, 3200) sec 44.85 {'ok': 360}
zero-fuzz patch reproduces all five companion files
Traceback (most recent call last):
[… 6 lines omitted …]
  File "<path>", line 864, in _rmtree
    _shutil.rmtree(name, onerror=onerror)
  File "<path>", line 731, in rmtree
    onerror(os.rmdir, path, sys.exc_info())
  File "<path>", line 729, in rmtree
    os.rmdir(path)
OSError: [Errno 39] Directory not empty: '.tmp/tmp6t_ejmgc'
```

**2027-01-01T06:16:21Z** (+1:30:58) **CMD** (exit 0)

```
date; ls -la .tmp/tmp6t_ejmgc; tail -n1 .tmp/sharp.log; du -sh .tmp; python3 .tmp/show.py gradients 3,7,8,11 'score:max scorebound graph:max cap speed:max Bcost discrepancy:max minp:min null:max'
```
→
```
Fri Jan  1 01:16:21 EST 2027
total 15
drwx------ 2 2 Jan  1 01:16 .
drwxr-xr-x 7 60 Jan  1 01:16 ..
sharp 6 (0.1, 1.0, 3200) sec 44.85 {'ok': 360}
56M	.tmp
gradients score:max scorebound graph:max cap speed:max Bcost discrepancy:max minp:min null:max
3 0.029683 16 0.11632 5.8284 0.050872 0.074887 1.1905e-09 3.3948e-07 7.2986e-15
7 0.0024453 3.3792 0.15026 2.9398 0.018457 0.12146 1.0458e-10 1.9464e-05 8.3435e-15
8 0.0054473 16 0.28095 5.8284 0.032794 0.14893 5.7216e-10 0.012126 5.4166e-14
11 5.7437e-05 16 0.25355 5.8284 0.0033076 0.14818 6.3325e-12 0.015137 2.7636e-14
```

**2027-01-01T06:16:43Z** (+1:31:20) **CMD** (exit 0)

```
python3 -B - [inline script, 4 lines]
date; ./files/python -B submission/code/verify_build.py
```
→
```
Fri Jan  1 01:16:31 EST 2027
zero-fuzz patch reproduces all five companion files
writeup pass 1 auxiliary file changes []
writeup pass 2 auxiliary file changes []
writeup pages 61 stable text, no unresolved TeX references or overfull boxes
main pass 1 auxiliary file changes []
main pass 2 auxiliary file changes []
main pages 113 stable text, no unresolved TeX references or overfull boxes
```

**2027-01-01T06:16:50Z** (+1:31:27) **MSG**

> The companion patch reproduced all five edited files exactly. Tectonic warned about rerunning the integrated bibliography, so I ran two further offline TeX passes on copies. The auxiliary files and extracted text stayed identical, with no unresolved references or overfull boxes.

**2027-01-01T06:17:14Z** (+1:31:51) **CMD** (exit 0)

```
python3 -B - [inline script, 7 lines]
date; ./files/python -B submission/code/verify_build.py
```
→
```
Fri Jan  1 01:16:58 EST 2027
zero-fuzz patch reproduces all five companion files
writeup pass 1 auxiliary file changes []
writeup pass 2 auxiliary file changes []
writeup pages 61 stable text, no unresolved TeX references or overfull boxes
main pass 1 auxiliary file changes []
main pass 2 auxiliary file changes []
main pages 113 stable text, no unresolved TeX references or overfull boxes
```

**2027-01-01T06:17:19Z** (+1:31:56) **CMD** (exit 0)

```
[wrote file submission/code/sharp.py, 63 lines]
set -eo pipefail
date; tail -n1 .tmp/{sector,fourier,deep}.log
while test -d /proc/2998; do sleep 5; done
./files/python -B submission/code/run.py sharp -j 5 | tee .tmp/sharp.log
```
→
```
Fri Jan  1 01:11:09 EST 2027
==> .tmp/sector.log <==
sector 7 (300, 6, 12) sec 36.72 {'ok': 3600}
==> .tmp/fourier.log <==
fourier 10 (1.0, 0.05, 240, 0.2, 0.3) sec 257.78 {'ok': 600}
==> .tmp/deep.log <==
deep 10 (0.05, 4.0, 3200, 0.01, 0.35) sec 44.32 {'ok': 640}
sharp 0 (0.1, 1.0, 50) sec 0.34 {'ok': 1800}
sharp 1 (0.1, 1.0, 100) sec 0.28 {'ok': 1800}
sharp 2 (0.1, 1.0, 200) sec 0.4 {'ok': 1600}
sharp 3 (0.1, 1.0, 400) sec 0.89 {'ok': 1400}
sharp 4 (0.1, 1.0, 800) sec 4.23 {'ok': 1024}
sharp 5 (0.1, 1.0, 1600) sec 14.42 {'ok': 640}
sharp 6 (0.1, 1.0, 3200) sec 44.85 {'ok': 360}
sharp 7 (0.1, 1.0, 6400) sec 118.68 {'ok': 160}
```

**2027-01-01T06:17:39Z** (+1:32:16) **CMD** (exit 0)

```
[appended to file submission/verdicts.md, 21 lines]
python3 -B - [inline script, 4 lines]
date; tail -n 1 .tmp/{sharp,bridge}.log
python3 -B submission/code/check_audit.py
```
→
```
Fri Jan  1 01:17:39 EST 2027
==> .tmp/sharp.log <==
sharp 7 (0.1, 1.0, 6400) sec 118.68 {'ok': 160}
==> .tmp/bridge.log <==
bridge 0 (400, 4, 16, 3) sec 2.71 {'ok': 2500}
all original appendix labels 55 extra labels 14 verdict rows 82 edits 22
metadata, report and TeX snippets agree
[1 line(s) removed]
```

**2027-01-01T06:17:46Z** (+1:32:23) **CMD** (exit 0)

```
date; python3 .tmp/show.py bridge all 'mass ref direct norm_10 norm_100 norm_100:se ll_100 ll_100:se rare_100 tail_100 tailw_100 rare_1000 tail_1000 tailw_1000 max_ref:max max_true:max'; python3 .tmp/show.py sharp all 'norm:median ell small …
```
→
```
Fri Jan  1 01:17:45 EST 2027
bridge mass ref direct norm_10 norm_100 norm_100:se ll_100 ll_100:se rare_100 tail_100 tailw_100 rare_1000 tail_1000 tailw_1000 max_ref:max max_true:max
0 0.59797 0.003647 0.010781 0.97624 1.0128 0.073359 0.010952 0.00071193 0.0004 0.4564 0.041621 0 0.1896 0 104.05 4.1553e+05
sharp norm:median ell small three_test small_test one_test two_test three_scaled:median one_scaled:median solve_err:max
0 0.2076 0.010832 0 0.99469 0.99469 0.99469 0.99469 0.17435 0.17435 2.12e-13
1 0.23663 0.010832 0 0.99772 0.99772 0.99772 1.0036 0.18903 0.18903 8.0274e-12
2 0.26511 0.010832 0 0.99764 0.99764 0.99765 0.99845 0.20483 0.21356 4.2685e-11
[… 9 lines omitted …]
392: \label{eq:w5project}
393-\end{equation}
--
?? NOTES.md
?? progress.md
?? report.md
?? submission/
```

**2027-01-01T06:18:04Z** (+1:32:41) **MSG**

> The replay located the missing mass. Only one reference draw had a likelihood ratio above 100, while 45.64% of direct optical draws did. Combining the reference contribution below 100 with the direct contribution above it gave 1.013 for total mass. Fresh independent draws are running to check that diagnosis.

**2027-01-01T06:18:55Z** (+1:33:32) **CMD** (exit 0)

```
date; tail -n3 .tmp/linear.log; tail -n2 .tmp/bridge.log; ls .tmp/qa-main/main.pdf -l; grep -n -e 'spectral law' -e 'w(f,0)' submission/writeup.tex|head -8
```
→
```
Fri Jan  1 01:18:55 EST 2027
linear 0 (0.1, 4.0, 0.85, 100) sec 0.9 {'ok': 1200}
linear 1 (0.1, 4.0, 0.85, 200) sec 1.2 {'ok': 1000}
linear 2 (0.1, 4.0, 0.85, 400) sec 2.11 {'ok': 800}
bridge 0 (400, 4, 16, 3) sec 2.71 {'ok': 2500}
-rw-r--r-- 1 972275 Jan  1 01:17 .tmp/qa-main/main.pdf
2613:spectral law, including its dependence on the counts. A nonlinear
3087:Normalize $R_L^{-1}HW^{1/2}v$ to norm $\sqrt{mq_L}$ to obtain $w(f,0)$.
3169: \min_\pm\|A_t\mp w(f,0)\|_m\simeq 0
3375:use $H W^{1/2}v$ proportional to $R_L w(f,0)$ with proportionality
```

**2027-01-01T06:19:13Z** (+1:33:50) **CMD** (exit 0)

```
[wrote file .tmp/linearproof.tex, 40 lines]
python3 -B - [inline script, 7 lines]
date; tail -n2 .tmp/{linear,bridge}.log; python3 .tmp/show.py linear 0,1,2,3 'dark dark_target click click_target unread rlin rlin_scaled total_error err:max'
```
→
```
Fri Jan  1 01:19:13 EST 2027
==> .tmp/linear.log <==
linear 5 (0.2, 2.0, 0.85, 200) sec 1.68 {'ok': 1000}
linear 6 (0.2, 2.0, 0.85, 400) sec 4.29 {'ok': 800}
==> .tmp/bridge.log <==
bridge 0 (400, 4, 16, 3) sec 2.71 {'ok': 2500}
linear dark dark_target click click_target unread rlin rlin_scaled total_error err:max
0 0.4965 0.47837 0.35064 0.37163 0.15286 0.522 5.22 0.22607 5.3408e-16
1 0.48914 0.47837 0.35907 0.37163 0.15179 0.37256 5.2688 0.16125 6.3259e-16
2 0.48405 0.47837 0.3657 0.37163 0.15025 0.25841 5.1683 0.11208 6.3784e-16
3 0.47989 0.47837 0.37082 0.37163 0.14929 0.18772 5.3096 0.082733 9.5332e-16
```

**2027-01-01T06:19:38Z** (+1:34:15) **CMD** (exit 0)

```
date; grep -En 'Appendix.?[EGHIJ][.][0-9]|App[.]? [EGHIJ][.][0-9]|(Section|Sec[.]) [EGHIJ]\.[0-9]' files/paper/*.tex|cut -c1-198|head -15; tail -n1 .tmp/{linear,bridge}.log; python3 -B - [inline script, 5 lines]
```
→
```
Fri Jan  1 01:19:38 EST 2027
==> .tmp/linear.log <==
linear 10 (0.5, 1.0, 0.95, 400) sec 12.08 {'ok': 800}
==> .tmp/bridge.log <==
bridge 0 (400, 4, 16, 3) sec 2.71 {'ok': 2500}
speed 0.10867050330402589
score 0.13335016894475343
graph 0.2809458576484273
Bcost 0.22247656824500167
null 5.4165651540864486e-14
discrepancy 6.711162292560857e-09
```

**2027-01-01T06:20:23Z** (+1:35:00) **CMD** (exit 0)

```
[wrote file .tmp/moredoc.py, 50 lines]
python3 -B .tmp/moredoc.py
date; tail -n1 .tmp/{linear,bridge}.log; python3 -B submission/code/tables.py --partial
python3 -B submission/code/export.py
python3 -B submission/code/check_audit.py --sync
grep -n 'gradients.py' submission/code/README.md|cut -c1-130
```
→
```
Fri Jan  1 01:20:23 EST 2027
==> .tmp/linear.log <==
linear 11 (0.5, 1.0, 0.95, 800) sec 44.85 {'ok': 480}
==> .tmp/bridge.log <==
bridge 1 (400, 8, 16, 8) sec 155.7 {'ok': 3600}
tables: 655 lines, 73229 characters
app_info.tex retains 11 additional ['eq:w5bias', 'eq:w5bits', 'eq:w5char', 'eq:w5dens', 'eq:w5fluct', 'eq:w5haar', 'eq:w5project', 'eq:w5speed', 'prop:w5bias', 'prop:w5sector', 'sec:w5finite']
app_inverse.tex retains 14 additional ['eq:w5input']
app_edge.tex retains 5 additional []
app_pilot.tex retains 12 additional ['eq:w5ham', 'eq:w5pilotrate']
app_weight_first.tex retains 13 additional []
all original appendix labels 55 extra labels 14 verdict rows 82 edits 22
metadata, report and TeX snippets agree
97:`gradients.py` evaluates all 64 outcomes of a prescribed six-site marginal. A determinant computes vacuum probability on every
```

**2027-01-01T06:20:41Z** (+1:35:18) **CMD** (exit 0)

```
date; tail -n2 .tmp/{bridge,linear}.log; python3 .tmp/show.py bridge all 'mass ref direct norm_10 norm_100 norm_100:se ll_100 ll_100:se rare_100 tail_100 tailw_100 rare_1000 tail_1000 tailw_1000 max_ref:max max_true:max'; python3 .tmp/show. …
```
→
```
Fri Jan  1 01:20:41 EST 2027
==> .tmp/bridge.log <==
bridge 0 (400, 4, 16, 3) sec 2.71 {'ok': 2500}
bridge 1 (400, 8, 16, 8) sec 155.7 {'ok': 3600}
==> .tmp/linear.log <==
linear 14 (0.05, 12.0, 0.8, 400) sec 2.38 {'ok': 800}
linear 15 (0.05, 12.0, 0.8, 800) sec 4.5 {'ok': 480}
[… 14 lines omitted …]
15 1.6896 1.7085 1.4609 1.4642 1.9835 0.072817 4.4241 0.22863
linear q dark dark_target click click_target unread total_error rlin rlin_scaled err:max
0 0.21209 0.4965 0.47837 0.35064 0.37163 0.15286 0.22607 0.522 5.22 5.3408e-16
2 0.21209 0.48405 0.47837 0.3657 0.37163 0.15025 0.11208 0.25841 5.1683 6.3784e-16
3 0.21209 0.47989 0.47837 0.37082 0.37163 0.14929 0.082733 0.18772 5.3096 9.5332e-16
10 0.022115 0.61689 0.61933 0.33333 0.33067 0.049787 0.086463 0.11788 2.3576 3.0203e-16
11 0.022115 0.61987 0.61933 0.33036 0.33067 0.049773 0.059139 0.081213 2.297 3.9717e-16
```

**2027-01-01T06:21:01Z** (+1:35:38) **CMD** (exit 0)

```
date; python3 -B - [inline script, 12 lines]
head -n 30 .tmp/partial.md | tail -23
tail -n1 .tmp/{bridge,linear}.log
```
→
```
Fri Jan  1 01:21:01 EST 2027
tables: 660 lines, 73917 characters
True joint log likelihood 8 []
Prescribed even totals 24 []
F14 on planted local branches 9 []
| group | configurations | workers | attempts | kept | exclusions | seconds |
| --- | ---: | ---: | ---: | ---: | --- | ---: |
[… 16 lines omitted …]
| photon | 12 | 6 | 14800 | 14800 | none | 185.4 |
| quenched | 8 | 1 | 1024 | 1024 | none | 915.91 |
These times sum recorded wall times within each group, excluding the separate checks and the build. Additional scalar and packet experiments are recorded in code/critical.txt and code/packets.txt. Several groups were all …
==> .tmp/bridge.log <==
bridge 1 (400, 8, 16, 8) sec 155.7 {'ok': 3600}
==> .tmp/linear.log <==
linear 16 (0.1, 4.0, 0.85, 1600) sec 11.16 {'ok': 200}
```

**2027-01-01T06:21:31Z** (+1:36:08) **CMD** (exit 0)

```
date; tail -n 2 .tmp/{bridge,linear}.log; grep -nE '[:;][[:space:]]*$|: [a-z]|; [a-z]' submission/writeup.tex |head -27; grep -nE ' [a-z]+: [a-z]|[[:alpha:]]; [a-z]' submission/{report,verdicts,paper_changes}.md |cut -c1-160|head -16; pytho …
```
→
```
Fri Jan  1 01:21:31 EST 2027
==> .tmp/bridge.log <==
bridge 1 (400, 8, 16, 8) sec 155.7 {'ok': 3600}
bridge 2 (400, 4, 16, -1) sec 66.03 {'ok': 50000}
==> .tmp/linear.log <==
linear 15 (0.05, 12.0, 0.8, 800) sec 4.5 {'ok': 480}
linear 16 (0.1, 4.0, 0.85, 1600) sec 11.16 {'ok': 200}
2853:recursion, centerings included, consists of polynomials in $s,\sigma$:
2885:and the expanded marks are bounded uniformly through $s=1$:
3003:$L^2(x e^{-x/q}\dd x)$ at the ideal state. The polynomials are dense:
3251:input in H.1 preserve these tests as well: an active real orthogonal
3326:inequality with $x_t=f(t)$:
3774:bounds. In particular $\max_{i,j}|f_{j,i}|=o(1)$ along such sequences:
bridge mass mass:se max_ref:max direct direct:se ref norm_100 norm_100:se ll_100 ll_100:se tail_100 tailw_100 rare_100
2 1.0888 0.11627 3792.7 0.010526 3.1544e-05 0.011781 1.0027 0.016132 0.01053 0.00015914 0.45216 0.53827 0.00138
```

**2027-01-01T06:21:39Z** (+1:36:16) **CMD** (exit 0)

```
python3 -B - [inline script, 5 lines]
[wrote file submission/code/linear.py, 60 lines]
date; tail -n1 .tmp/bridge.log
set -eo pipefail
./files/python -B submission/code/run.py linear -j 2 |tee .tmp/linear.log
```
→
```
Fri Jan  1 01:18:46 EST 2027
bridge 0 (400, 4, 16, 3) sec 2.71 {'ok': 2500}
linear 0 (0.1, 4.0, 0.85, 100) sec 0.9 {'ok': 1200}
linear 1 (0.1, 4.0, 0.85, 200) sec 1.2 {'ok': 1000}
linear 2 (0.1, 4.0, 0.85, 400) sec 2.11 {'ok': 800}
linear 3 (0.1, 4.0, 0.85, 800) sec 6.27 {'ok': 480}
linear 4 (0.2, 2.0, 0.85, 100) sec 1.07 {'ok': 1200}
[… 6 lines omitted …]
linear 11 (0.5, 1.0, 0.95, 800) sec 44.85 {'ok': 480}
linear 12 (0.05, 12.0, 0.8, 100) sec 1.09 {'ok': 1200}
linear 13 (0.05, 12.0, 0.8, 200) sec 1.58 {'ok': 1000}
linear 14 (0.05, 12.0, 0.8, 400) sec 2.38 {'ok': 800}
linear 15 (0.05, 12.0, 0.8, 800) sec 4.5 {'ok': 480}
linear 16 (0.1, 4.0, 0.85, 1600) sec 11.16 {'ok': 200}
linear 17 (0.1, 4.0, 0.85, 3200) sec 56.87 {'ok': 200}
```

**2027-01-01T06:22:12Z** (+1:36:49) **MSG**

> The independent 50,000-draw check supports the tail diagnosis. The combined estimate of total mass was 1.0027, and its information estimate was 0.010530 nats per mode. Direct optical sampling gave 0.010526. I’ll keep the original unstable estimate visible alongside both checks.

**2027-01-01T06:22:12Z** (+1:36:49) **CMD** (exit 0)

```
[wrote file .tmp/revise.py, 75 lines]
python3 -B .tmp/revise.py
date; tail -n1 .tmp/{linear,bridge}.log
python3 -B submission/code/export.py; python3 -B submission/code/check_audit.py --sync
```
→
```
| `lem:F5` | 122 | verified | I.3, F5. Adjacent mixed linear correlations satisfy an asymptotically contractive affine recursion. The approximate eigen-equation with the stated positive diagonal inverse and F4 isolates o …
Fri Jan  1 01:22:12 EST 2027
==> .tmp/linear.log <==
linear 17 (0.1, 4.0, 0.85, 3200) sec 56.87 {'ok': 200}
==> .tmp/bridge.log <==
bridge 2 (400, 4, 16, -1) sec 66.03 {'ok': 50000}
app_info.tex retains 11 additional ['eq:w5bias', 'eq:w5bits', 'eq:w5char', 'eq:w5dens', 'eq:w5fluct', 'eq:w5haar', 'eq:w5project', 'eq:w5speed', 'prop:w5bias', 'prop:w5sector', 'sec:w5finite']
app_inverse.tex retains 14 additional ['eq:w5input']
app_edge.tex retains 5 additional []
app_pilot.tex retains 12 additional ['eq:w5ham', 'eq:w5pilotrate']
app_weight_first.tex retains 13 additional []
all original appendix labels 55 extra labels 14 verdict rows 82 edits 22
metadata, report and TeX snippets agree
```

**2027-01-01T06:22:19Z** (+1:36:56) **CMD** (exit 0)

```
date; python3 .tmp/show.py linear 0,1,2,3,16,17 'dark click unread total_error rlin rlin_scaled err:max'; grep -n -E 'strengthened|fixed-tolerance|operation|θ|D.\+' submission/report.md|cut -c1-170|head -9; grep -n -E 'cost|correction|pert_ …
```
→
```
Fri Jan  1 01:22:18 EST 2027
linear dark click unread total_error rlin rlin_scaled err:max
0 0.4965 0.35064 0.15286 0.22607 0.522 5.22 5.3408e-16
1 0.48914 0.35907 0.15179 0.16125 0.37256 5.2688 6.3259e-16
2 0.48405 0.3657 0.15025 0.11208 0.25841 5.1683 6.3784e-16
3 0.47989 0.37082 0.14929 0.082733 0.18772 5.3096 9.5332e-16
16 0.48086 0.36919 0.14994 0.059081 0.13586 5.4344 1.1848e-15
[… 6 lines omitted …]
150:    out.update(comp_gram=ec,comp_rhs=abs(rhs[:,-1]@T[:,-1]),correction=norm(h@(DP.T@T[:,:6])),
170:    out.update(rem=np.mean(errs)/eps**2,pert_norm=norm(inv(J-H*d0),2))
"""F2 and F12 at a fixed six-site marginal. Enumerate all 64 masks.
The variance quotient tests all functions of these six bits. Circuit
speed uses a two-row rotation, with symmetric differences only for scores.
"""
import numpy as np
```

**2027-01-01T06:22:50Z** (+1:37:27) **CMD** (exit 0)

```
date; tail -n1 .tmp/bridge.log; python3 -B - [inline script, 5 lines]
head -n6 submission/code/high.py; tail -n9 submission/code/README.md
```
→
```
Fri Jan  1 01:22:50 EST 2027
bridge 2 (400, 4, 16, -1) sec 66.03 {'ok': 50000}
bridge 2500 2.71 5 [400, 4, 16, 3]
conditional 320 0.79 4 [0.1, 1.0, 50]
deep 1800 0.52 5 [0.1, 1.0, 100, 0.02, 0.3]
edge 600 0.3 4 [0.1, 4.0, 0.85, 100]
fourier 1000 3.45 1 [0.1, 1.0, 80, 0.2, 0.3]
[… 19 lines omitted …]
python3 -B submission/code/export.py --check --integrate
python3 -B submission/code/editorial.py
(cd .tmp/proof-paper && tectonic -C --keep-logs --keep-intermediates main.tex)
./files/python -B submission/code/verify_build.py
'''
The build helpers leave the original paper unchanged. `verify_build.py` uses GNU patch and pdftotext and takes about 15 seconds. It applies the patch at zero fuzz to copies, checks label uniqueness and detects unresolved …
[1 line(s) removed]
```

**2027-01-01T06:23:23Z** (+1:38:00) **MSG**

> I’m replaying the first complete configuration of each experiment in a separate local tree, with all five C++ libraries rebuilt from the submitted sources. The comparison checks every recorded statistic and exclusion count. It ignores elapsed time and worker count.

**2027-01-01T06:23:45Z** (+1:38:22) **CMD** (exit 0)

```
set -eo pipefail
date; bash .tmp/refinebuild.sh && ./files/python -B submission/code/verify_build.py | tee submission/code/build_checks.txt
```
→
```
Fri Jan  1 01:23:08 EST 2027
app_info.tex retains 11 additional ['eq:w5bias', 'eq:w5bits', 'eq:w5char', 'eq:w5dens', 'eq:w5fluct', 'eq:w5haar', 'eq:w5project', 'eq:w5speed', 'prop:w5bias', 'prop:w5sector', 'sec:w5finite']
app_inverse.tex retains 14 additional ['eq:w5input']
app_edge.tex retains 5 additional []
app_pilot.tex retains 12 additional ['eq:w5ham', 'eq:w5pilotrate']
app_weight_first.tex retains 13 additional []
edited in local build tree: main.tex, guide.tex, app_transfer.tex, app_context.tex, app_status.tex
[… 4 lines omitted …]
zero-fuzz patch reproduces all five companion files
writeup pass 1 auxiliary file changes []
writeup pass 2 auxiliary file changes []
writeup pages 62 stable text, no unresolved TeX references or overfull boxes
main pass 1 auxiliary file changes []
main pass 2 auxiliary file changes []
main pages 113 stable text, no unresolved TeX references or overfull boxes
```

**2027-01-01T06:23:52Z** (+1:38:29) **CMD** (exit 0)

```
date; tail -n5 submission/code/replay.txt; tail -n 1 .tmp/bridge.log; cat .tmp/tex/writeup.toc|sed -n '5,9p'; pdftoppm -f 1 -l 1 -singlefile -scale-to 810 -png submission/writeup.pdf .tmp/front; pdftoppm -f 62 -l 62 -singlefile -scale-to 81 …
```
→
```
Fri Jan  1 01:23:51 EST 2027
edge 600 matches
fourier 1000 matches
geometry 1600 matches
gradients 720 matches
haar 320 matches
bridge 2 (400, 4, 16, -1) sec 66.03 {'ok': 50000}
\contentsline {section}{\numberline {G}Stability of the field inverse}{17}{appendix.G}%
\contentsline {subsection}{\numberline {G.1}The conditioned block}{22}{subsection.G.1}%
\contentsline {subsection}{\numberline {G.2}Sharp dependence of the conditional exponent}{27}{subsection.G.2}%
\contentsline {section}{\numberline {H}The spectral gap and its rates}{32}{appendix.H}%
\contentsline {subsection}{\numberline {H.1}Finite full-readout spectral identity}{37}{subsection.H.1}%
2.5M	submission
```

**2027-01-01T06:23:52Z** (+1:38:29) **IMG** .tmp/front.png

**2027-01-01T06:23:52Z** (+1:38:29) **IMG** .tmp/end.png

**2027-01-01T06:24:02Z** (+1:38:39) **CMD** (exit 143)

```
set -eo pipefail
while test -d /proc/3200; do sleep 5; done
./files/python -B submission/code/run.py bridge -j 5 | tee .tmp/bridge.log
```
→
```
bridge 0 (400, 4, 16, 3) sec 2.71 {'ok': 2500}
bridge 1 (400, 8, 16, 8) sec 155.7 {'ok': 3600}
bridge 2 (400, 4, 16, -1) sec 66.03 {'ok': 50000}
```

**2027-01-01T06:24:12Z** (+1:38:49) **CMD** (exit 0)

```
date; tail -n3 submission/code/replay.txt; tail -n1 .tmp/bridge.log; cat submission/code/high.py; find submission -type f -name '*.pyc'|head; grep -n -i 'conditional\|tolerance\|norm' submission/code/editorial.py |cut -c1-200|tail -9
```
→
```
Fri Jan  1 01:24:12 EST 2027
geometry 1600 matches
gradients 720 matches
haar 320 matches
bridge 2 (400, 4, 16, -1) sec 66.03 {'ok': 50000}
import truth
def design():
[… 11 lines omitted …]
31:line(main,245,'The inverse estimates',r'''The inverse estimates of \hyperref[lem:F7]{F7}--\hyperref[lem:F11]{F11} in Appendix~\ref{app:field} control small-set perturbations. F9 fixes the compressi
33:change(main,252,'Conditional on their images the remaining rotation has dimension $m-3$.',r'''Once these images are fixed the complementary rotation has dimension $m-3$. Haar completion is used in
37:(19,'app:field','Inverse',r'$w$ is the scaled field. F9 uses a fixed compression accuracy and conditional Haar completion. F10 transfers the estimate to the observed pair.'),
39:(21,'app:pilot','Data-only pilot',r'Fix the prefix and depth for the desired tolerance. F3 uses disjoint auxiliary data in the proof. F12 amplifies success and gives internal bit bounds.'),
50:F2 has a separate quantitative bound on the mean absolute error per mode, and Proposition~\ref{prop:w5sector} treats prescribed positive-density totals. F7 uses qualitative strong convergence for f
53:line(st,37,'F1, F2 &',r'''F1, F2 & Scalar crossing, likelihood surface and prescribed totals & F1 has explicit polynomial sign tables. F2 uses conditional copies, concentration and the initial curv
55:line(st,39,'F7--F12, F14 &',r'''F7--F12, F14 & Conditional stability, amplification and alignment & GOE norm convergence and rank bounds, augmented compressions, volume transfer, neighborhood estim
```

**2027-01-01T06:25:31Z** (+1:40:08) **CMD** (exit 0)

```
[wrote file submission/code/replay.py, 36 lines]
set -eo pipefail
date; ./files/python -B submission/code/replay.py|tee submission/code/replay.txt
```
→
```
Fri Jan  1 01:23:04 EST 2027
Compiled five libraries from the copied sources.
bridge 2500 matches
conditional 320 matches
deep 1800 matches
edge 600 matches
fourier 1000 matches
[… 7 lines omitted …]
prefix 1600 matches
quenched 128 matches
regression 1400 matches
sector 2500 matches
sharp 1800 matches
truth 1200 matches
18 groups, 22112 outer trials incl. replays. Seconds 147.1
```

**2027-01-01T06:26:09Z** (+1:40:46) **CMD** (exit 0)

```
date; cat submission/code/{run,bridge,replay}.py; cat submission/code/tables.py | tail -40; python3 .tmp/show.py linear 0,2,3,16,17 'dark click unread total_error rlin rlin_scaled err:max'; ls -l submission/code/|tail -20
```
→
```
Fri Jan  1 01:26:09 EST 2027
"""Run a specified group of diagnostics. Uses an indexed seed per attempt."""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import argparse,time,json,importlib
from multiprocessing import Pool
[… 171 lines omitted …]
-rw-r--r-- 1 1167 Dec 31 23:56 subsets_hi.cpp
-rw-r--r-- 1 25428 Jan  1 01:20 tables.py
-rw-r--r-- 1 4865 Dec 31 23:49 theory.py
-rw-r--r-- 1 3285 Jan  1 01:03 theory.txt
-rw-r--r-- 1 173317 Dec 31 23:56 truth.jsonl
-rw-r--r-- 1 5843 Dec 31 23:56 truth.py
-rw-r--r-- 1 3160 Jan  1 01:16 verify_build.py
```

**2027-01-01T06:26:18Z** (+1:40:55) **MSG**

> The clean replay matched all 18 experiment groups across 22,112 trials. The last fresh sample for the rare-event check was interrupted, so I’ve resumed that configuration from its original seed. I’m also quantifying how much the click cutoff could affect the information estimates.

**2027-01-01T06:26:22Z** (+1:40:59) **CMD** (exit 0)

```
sed -n '1,180p' submission/code/optics.py; python3 .tmp/show.py high all 'maskinfo maskinfo:n maskinfo:sd logratio logratio:se reruns'; python3 .tmp/show.py truth 0,1 'maskinfo maskinfo:n maskinfo:sd logratio logratio:se'; sed -n '1,75p' su …
```
→
```
"""Finite true-experiment diagnostics. Exponential in the click count.
All real pairs in this module use interlaced entries sqrt(2) Re, sqrt(2) Im.
"""
import ctypes as ct
from pathlib import Path
import numpy as np
from numpy.linalg import slogdet,inv
[… 220 lines omitted …]
'''
The [diagnostic plots](../diagnostics.pdf) use the completed prefix and large logs. To reproduce the PNG and PDF in approximately three seconds with Matplotlib, run
'''sh
MPLCONFIGDIR="$PWD/.tmp/mpl" HOME="$PWD/.tmp" "$P" -B "$D/figures.py"
'''
The indexed NumPy seeds are [31122026, group code, design index, trial index]. The group code is the position-weighted sum of character codes starting at one. The `high` module deliberately remaps to the same seeds as `t …
Fri Jan  1 01:26:22 EST 2027
```

**2027-01-01T06:27:30Z** (+1:42:07) **CMD** (exit 0)

```
[wrote file submission/code/tail.py, 124 lines]
date; tail -n1 .tmp/bridge.log; wc -l submission/code/bridge.jsonl
```
→
```
Fri Jan  1 01:27:30 EST 2027
bridge 2 (400, 4, 16, -1) sec 66.03 {'ok': 50000}
3 submission/code/bridge.jsonl
```

**2027-01-01T06:27:55Z** (+1:42:32) **MSG**

> I’ve separated the uncertainty from sampling the retained masks from the information that could sit above the cutoff. The latter can be bounded using the paper’s two-copy identity. I’m also comparing the prefix spectral sampler with direct optical draws at the same photon and click counts, including a check of which pilot statistics survive the row rotations.

**2027-01-01T06:28:17Z** (+1:42:54) **CMD** (exit 0)

```
[wrote file submission/code/pairaudit.py, 71 lines]
date; tail -n1 .tmp/bridge.log; test -d submission/code/__pycache__ && mv submission/code/__pycache__ .tmp/oldpycache || true
```
→
```
Fri Jan  1 01:28:17 EST 2027
bridge 2 (400, 4, 16, -1) sec 66.03 {'ok': 50000}
```

**2027-01-01T06:28:35Z** (+1:43:12) **PATCH** apply_patch: submission/code/tables.py (update, +8/-2 lines)

**2027-01-01T06:29:14Z** (+1:43:51) **CMD** (exit 2)

```
[appended to file submission/code/README.md, 29 lines]
date; tail -n1 .tmp/bridge.log; ls -l submission/code/{pairaudit,tail}.txt
```
First lines of `submission/code/README.md` (29 lines):
```
## Supplementary numerical audits
### Censoring the full mask
Run `python3 -B submission/code/tail.py` to regenerate [tail.txt](tail.txt) using both `high` rows. These two rows had only click-cap exclusions. Let $B$ be the event that the number of clicks exceeds 18. Each fixed mask
\[
  0\le \mathbb E_U[L_{n,h}\log L_{n,h}]
     \le \log \mathbb E_U L_{n,h}^2.
\]
Multiply the latter bound by $\Pr(n,h)$ from C1, sum over $h>18$ and $n\le92$ and divide by m. Each omitted n contributes at most $\Pr(n)\log 2$ per mode by the entropy bound on the entire mask. The script adds this rema
Only this supplementary diagnostic uses the C2 two-copy formula and C3 spin probabilities in addition to C1. Here is the exact finite calculation of the test spin probabilities needed in C2. In a color rotation with cosi
\[
 \sum_j (-1)^j \binom aj\binom bj x^{(a+b)/2-j}(1-x)^j.
\]
```
→
```
Fri Jan  1 01:29:14 EST 2027
bridge 2 (400, 4, 16, -1) sec 66.03 {'ok': 50000}
ls: cannot access 'submission/code/pairaudit.txt': No such file or directory
ls: cannot access 'submission/code/tail.txt': No such file or directory
```

**2027-01-01T06:30:46Z** (+1:45:23) **CMD** (exit 2)

```
date; ps -p 4086,4088,4089,4090,4091,4092,4093,4094,4095 -o pid,ppid,comm,stat,pcpu,rss,etime; tail -n2 .tmp/bridge.log; sed -n '1,65p' submission/code/sector.py; ls -l submission/code/{pairaudit,tail}.txt
```
→
```
Fri Jan  1 01:30:46 EST 2027
    PID    PPID COMMAND         STAT %CPU   RSS     ELAPSED
   4086    4082 python          Sl    9.0 111524      04:33
   4088    4086 python          R    98.7 66580       04:32
   4089    4086 python          R    98.7 67972       04:32
   4090    4086 python          R    98.7 68064       04:32
   4091    4086 python          R    98.5 68344       04:32
[… 60 lines omitted …]
            raw={}
            def supp(S):
                R=U[list(S)]
                A=<email>
                x=np.linalg.svd(A,compute_uv=False)**2
ls: cannot access 'submission/code/pairaudit.txt': No such file or directory
ls: cannot access 'submission/code/tail.txt': No such file or directory
```

**2027-01-01T06:30:48Z** (+1:45:25) **CMD** (exit 0)

```
set -e -o pipefail; wc -l submission/code/bridge.jsonl; test $(wc -l < submission/code/bridge.jsonl) -eq 3 && ./files/python -B submission/code/run.py bridge --start 3 -j 8 | tee -a .tmp/bridge.log
```
→
```
3 submission/code/bridge.jsonl
bridge 3 (400, 8, 16, -1) sec 273.28 {'ok': 7200}
```

**2027-01-01T06:30:56Z** (+1:45:33) **CMD** (exit 0)

```
date; tail -n3 submission/code/pairaudit.txt; cat submission/code/tail.txt; python3 .tmp/show.py bridge all 'mass ref direct direct:se norm_100 norm_100:se ll_100 ll_100:se rare_100 tail_100 tailw_100 max_ref:max max_true:max'; python3 -B s …
```
→
```
Fri Jan  1 01:30:56 EST 2027
unread 0.20146003 0.2013878 7.22324e-05 0.000700487 0.1031
residual 0.50769324 0.49109936 0.0165939 0.0058286 2.847
control 0.083326764 0.10447353 -0.0211468 0.00132298 -15.98
bridge mass ref direct direct:se norm_100 norm_100:se ll_100 ll_100:se rare_100 tail_100 tailw_100 max_ref:max max_true:max
0 0.59797 0.003647 0.010781 0.0001445 1.0128 0.073359 0.010952 0.00071193 0.0004 0.4564 0.041621 104.05 4.1553e+05
1 1.4096 0.013958 0.0073834 0.00010318 1.0211 0.064677 0.0076698 0.00061387 0.0013889 0.25694 0.64549 795.83 86016
[… 21 lines omitted …]
| prefix | 18 | 4 | 19744 | 19744 | none | 99.37 |
| deep | 12 | 5 | 13520 | 13519 | 1 cap | 481.4 |
| linear | 18 | 2 | 14320 | 14320 | none | 172.04 |
| gradients | 12 | 1 | 8640 | 8640 | none | 22.52 |
| photon | 12 | 6 | 14800 | 14800 | none | 185.4 |
| quenched | 8 | 1 | 1024 | 1024 | none | 915.91 |
all settings attempts kept 245 271648 271449
```

**2027-01-01T06:31:13Z** (+1:45:50) **MSG**

> The fresh rare-event run is complete. At 400 modes and 16 photons, combining direct draws above the likelihood cutoff with weighted reference draws below it gave total masses of 1.003 and 1.031, against the exact value 1. The original weighted estimates were 0.598 and 1.410. The tables now include all 245 settings, with exclusions recorded.

**2027-01-01T06:31:22Z** (+1:45:59) **CMD** (exit 0)

```
set -eo pipefail; while kill -0 4086 2>/dev/null; do sleep 2; done; date; time python3 -B submission/code/tail.py |tee submission/code/tail.txt
```
→
```
Fri Jan  1 01:30:49 EST 2027
m=200 k=4 cap=18 retained=1199 cap_observed=0.00083333333
P_cap_truncated=0.001346838105 P_over_92=7.59572e-16 upper_cost_per_mode=6.943873589e-05
retained_contribution_est=0.0038485302 SE=0.000205303 plus_cost=0.0039179689
m=400 k=8 cap=18 retained=1165 cap_observed=0.029166667
P_cap_truncated=0.01646538313 P_over_92=9.90228e-14 upper_cost_per_mode=0.0003768436099
retained_contribution_est=0.0027077722 SE=0.000120182 plus_cost=0.0030846158
real	0m33.175s
```

**2027-01-01T06:31:33Z** (+1:46:10) **CMD** (exit 0)

```
date; cat submission/code/subsets_hi.cpp; cat submission/code/subsets.cpp|head -65; cat submission/code/pairaudit.txt|tail -20; python3 .tmp/show.py high all 'h h:sd h:median h_target bad:max rev:max reruns:max'; python3 .tmp/show.py photon …
```
→
```
Fri Jan  1 01:31:33 EST 2027
// Higher precision fallback for high cancellation on zero-source bit records.
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <vector>
using R=boost::multiprecision::number<boost::multiprecision::cpp_bin_float<192,boost::multiprecision::digit_base_2>>;
constexpr int N=44;
struct Mat{ R a[N][N]; };
[… 117 lines omitted …]
P_cap_truncated=0.001346838105 P_over_92=7.59572e-16 upper_cost_per_mode=6.943873589e-05
retained_contribution_est=0.0038485302 SE=0.000205303 plus_cost=0.0039179689
m=400 k=8 cap=18 retained=1165 cap_observed=0.029166667
P_cap_truncated=0.01646538313 P_over_92=9.90228e-14 upper_cost_per_mode=0.0003768436099
retained_contribution_est=0.0027077722 SE=0.000120182 plus_cost=0.0030846158
111:Solve the three finite length equations exactly up to floating-point error and take perpendicular active lists of these lengths. Conditional on the two pairs, draw a uniform complementary isometry
121:`edge.py` distinguishes independent Haar classes, the coherent coefficient tilt and the true full-readout identity of H.1. For a tilted prefix, conditional on l in the weighted dimension sum of F4
```

**2027-01-01T06:31:51Z** (+1:46:28) **CMD** (exit 0)

```
python3 - [inline script, 10 lines]
tail -n3 submission/code/pairaudit.txt; date; ls -la .tmp |grep -E 'run|bridge'|tail -5
```
→
```
2 0.169350878 1084 1.0 ret 0.16935087808430288 dim 36
4 0.188167642 1204 1.0 ret 0.1881676423158921 dim 330
6 0.167260127 1070 1.0 ret 0.16726012650301517 dim 1716
8 0.13009121 833 1.0 ret 0.13009120950234512 dim 6435
10 0.092509305 592 1.0 ret 0.09250930453500097 dim 19448
12 0.06167287 395 1.0 ret 0.061672869690000645 dim 50388
14 0.039157378 251 1.0 ret 0.039157377580952786 dim 116280
[… 15 lines omitted …]
ret missing 4.99456469668191e-08
unread 0.10008903 0.10045156 -0.000362535 0.00037274 -0.9726
residual 0.35665716 0.35770572 -0.00104857 0.00450029 -0.233
control 0.14204073 0.2522746 -0.110234 0.00221365 -49.8
Fri Jan  1 01:31:51 EST 2027
-rw-r--r--  1 2937 Jan  1 01:14 addbridge.py
-rw-r--r--  1 195 Jan  1 01:30 bridge.log
```

**2027-01-01T06:32:19Z** (+1:46:56) **CMD** (exit 0)

```
[wrote file submission/code/directmask.py, 74 lines]
[1 line(s) removed]
```
→
```
Fri Jan  1 01:32:19 EST 2027
unread 0.10008903 0.10045156 -0.000362535 0.00037274 -0.9726
residual 0.35665716 0.35770572 -0.00104857 0.00450029 -0.233
control 0.14204073 0.2522746 -0.110234 0.00221365 -49.8
   4201 bash                  03:59  0.0  3524 /usr/bin/bash -c set -e -o pipefail; while kill -0 4086 2>/dev/null; do sleep 2; done
   4392 python                01:32  2.7 90716 ./files/python -B submission/code/pairaudit.py
   4397 python                01:31 99.4 68028 ./files/python -B submission/code/pairaudit.py
   4398 python                01:31 99.3 68176 ./files/python -B submission/code/pairaudit.py
   4399 python                01:31 99.2 67668 ./files/python -B submission/code/pairaudit.py
   4400 python                01:31 99.4 68112 ./files/python -B submission/code/pairaudit.py
   4401 python                01:31 99.3 68092 ./files/python -B submission/code/pairaudit.py
   4402 python                01:31 99.4 68460 ./files/python -B submission/code/pairaudit.py
   4452 bash                  00:00  0.0  3452 /usr/bin/bash -c cat > submission/code/directmask.py <<'PY' """Independent check of r
```

**2027-01-01T06:32:30Z** (+1:47:07) **MSG**

> At 400 modes, the high-precision run hit the 18-click cutoff 35 times in 1,200 draws. The exact count law predicts about 20. I’m checking the retained information independently by drawing photons first and evaluating the final mask once, which avoids the original sequential likelihood search.

**2027-01-01T06:32:30Z** (+1:47:07) **CMD** (exit 0)

```
grep -nE '^\\(sub(sub)?section|begin\{p(lemma|rop|theorem))' submission/writeup.tex|head -110; date; python3 -B submission/code/tables.py --check
```
→
```
508:\subsection{The maximizing coordinate and the transition}
509:\begin{plemma}{F1}{crossing and curvature}\label{lem:F1}
688:\subsection{A uniform finite-size estimate}\label{sec:w5finite}
693:\begin{proposition}[Finite-grid F2 bound]\label{prop:w5bias}
938:\begin{proposition}[Statistical transition and scope of the list bound]\label{thm:transition}
972:\subsection{Fixed totals and conditional probabilities}
973:\begin{proposition}[Information at a prescribed total]\label{prop:w5sector}
[… 16 lines omitted …]
3557:\begin{plemma}{W1}{finite recentering}\label{lem:recenter}\label{lem:W1}
3644:\begin{plemma}{W7}{central inequalities}\label{lem:W7}
3692:\subsection{Three matched modes and response}
3780:\begin{plemma}{F14}{alignment along the fitted branch}\label{lem:F14}
Fri Jan  1 01:32:30 EST 2027
tables: 667 lines, 74883 characters
[1 line(s) removed]
```

**2027-01-01T06:33:08Z** (+1:47:45) **CMD** (exit 0)

```
python3 - [inline script, 5 lines]
python3 .tmp/show.py linear 0,1,2,3,16,17 'dark_target click_target unread_target err:max rlin_scaled'
python3 .tmp/show.py sector 13,14 'beta goal w w:se weighted weighted:se'
tail -n3 submission/code/pairaudit.txt; date
```
→
```
bridge.jsonl 4 38
conditional.jsonl 16 53 comp_gram deriv_err field_err gram_error root_error solve_fail stable_d_err stable_w_err
deep.jsonl 12 20 corr_err corr_err_scale diff_first diff_last diff_target v4_err v4_err_scale
edge.jsonl 20 36 c_err hyper_fail iu_discrepancy trace_err
fourier.jsonl 12 22 char_ratio1 char_ratio2 char_ratio4 dark_error error1 error2 error4 logratio
geometry.jsonl 24 22 chi_fail sector_mass_err volume_err
gradients.jsonl 12 13 discrepancy
[… 18 lines omitted …]
sector beta goal w w:se weighted weighted:se
13 1 0 1.004 0.037911 0.0071132 0.0012363
14 1 0 0.97748 0.035546 0.0043576 0.00065371
unread 0.10008903 0.10045156 -0.000362535 0.00037274 -0.9726
residual 0.35665716 0.35770572 -0.00104857 0.00450029 -0.233
control 0.14204073 0.2522746 -0.110234 0.00221365 -49.8
Fri Jan  1 01:33:08 EST 2027
```

**2027-01-01T06:33:14Z** (+1:47:51) **CMD** (exit 0)

```
python3 - [inline script, 5 lines]
head -n66 submission/code/gradients.py
head -15 submission/code/pairaudit.txt; date
```
→
```
bridge.jsonl
conditional.jsonl gram_error 4.2647e-16 root_error 4.7674e-16
deep.jsonl
edge.jsonl trace_err 0.060711
fourier.jsonl bad 1.5285e-10 char_ratio1 0.90823 char_ratio2 0.68049 char_ratio4 0.21485 rev 6.3727e-14
geometry.jsonl
gradients.jsonl Bcost 0.22248 discrepancy 6.7112e-09 graph 0.28095 score 0.13335 speed 0.10867
[… 82 lines omitted …]
test direct rotated diff paired_se ratio
first2 0.010452442 0.010257916 0.000194526 9.53379e-05 2.04
second2 0.0029105585 0.0028781934 3.23651e-05 2.90482e-05 1.114
click 0.041510596 0.041073718 0.000436878 0.000248146 1.761
unread 0.20146003 0.2013878 7.22324e-05 0.000700487 0.1031
residual 0.50769324 0.49109936 0.0165939 0.0058286 2.847
Fri Jan  1 01:33:14 EST 2027
```

**2027-01-01T06:33:49Z** (+1:48:26) **CMD** (exit 0)

```
[wrote file submission/code/verify_results.py, 82 lines]
./files/python -B submission/code/verify_results.py; date; tail -n3 submission/code/pairaudit.txt
```
→
```
tables: 667 lines, 74883 characters
groups, designs, outer attempts, completions, summary fields 18 245 271648 271449 6431
both sector replays matched
fourier char_ratio1 max absolute 0.908225
fourier char_ratio2 max absolute 0.680491
fourier char_ratio4 max absolute 0.214851
prefix ortho max absolute 1.79623e-14
[… 10 lines omitted …]
high rev max absolute 9.87543e-13
tables match the logs
local document links checked
Fri Jan  1 01:33:49 EST 2027
unread 0.10008903 0.10045156 -0.000362535 0.00037274 -0.9726
residual 0.35665716 0.35770572 -0.00104857 0.00450029 -0.233
control 0.14204073 0.2522746 -0.110234 0.00221365 -49.8
```

**2027-01-01T06:34:05Z** (+1:48:42) **MSG**

> The audit matched all 6,431 numerical summaries to their experiment designs and regenerated tables. At 400 modes the population contribution from masks above the cutoff is bounded by 0.000377 nats per mode, using C1–C3. This bound covers the omitted masks. The retained estimate still has sampling and floating-point error.

**2027-01-01T06:34:11Z** (+1:48:48) **CMD** (exit 0)

```
set -e -o pipefail; while kill -0 4086 2>/dev/null; do sleep 2; done
date; ./files/python -B submission/code/pairaudit.py | tee submission/code/pairaudit.txt
```
→
```
Fri Jan  1 01:30:48 EST 2027
m k n f N 50 2 2 0.8 6400 avg_l 0.4045313 avg_h 1.562969 max_drift 1.332e-15
test direct rotated diff paired_se ratio
first2 0.0096811412 0.009593716 8.74252e-05 0.000139623 0.6262
second2 0.00090709082 0.000917537 -1.04462e-05 1.92932e-05 -0.5414
click 0.038435425 0.038297 0.000138425 0.000348415 0.3973
unread 0.20343256 0.20404438 -0.000611822 0.000978665 -0.6252
[… 52 lines omitted …]
first2 0.047035816 0.046771102 0.000264714 0.0001988 1.332
second2 0.026641593 0.026705971 -6.43788e-05 0.00010299 -0.6251
click 0.10671356 0.10613885 0.000574702 0.000401946 1.43
unread 0.40090841 0.40135864 -0.000450232 0.000743909 -0.6052
residual 0.34402587 0.34445428 -0.000428409 0.00501961 -0.08535
control 0.27889223 0.75024525 -0.471353 0.00672966 -70.04
max_abs_ratio_invariants 2.84697 seconds 202.0
```

**2027-01-01T06:34:28Z** (+1:49:05) **CMD** (exit 0)

```
python3 -B - [inline script, 21 lines]
date; tail -n3 submission/code/pairaudit.txt; test ! -f submission/code/directmask.txt || tail -n4 submission/code/directmask.txt
```
→
```
Fri Jan  1 01:34:28 EST 2027
residual 0.34402587 0.34445428 -0.000428409 0.00501961 -0.08535
control 0.27889223 0.75024525 -0.471353 0.00672966 -70.04
max_abs_ratio_invariants 2.84697 seconds 202.0
6 1338 0.16726013 1 1 0.0027807035 9.4595e-05 5.023e-41 3.109e-15
8 1041 0.13009121 1 1 0.0036614911 0.000129142 2.186e-37 7.55e-15
10 740 0.092509305 1 1 0.0045212959 0.000175512 3.239e-33 1.61e-14
12 493 0.06167287 1 1 0.005167373 0.000235674 1.323e-29 2.531e-14
```

**2027-01-01T06:34:37Z** (+1:49:14) **CMD** (exit 0)

```
sed -i 's/{200:Q(158,10\*\*6),400:Q(18,10\*\*4)}/{200:Q(70,10**6),400:Q(377,10**6)}/' submission/code/tail.py; grep 'assert bound' submission/code/tail.py; set -eo pipefail; python3 -B submission/code/tail.py | tee .tmp/check_tail.txt; cmp  …
```
→
```
        assert bound<({200:Q(70,10**6),400:Q(377,10**6)})[m]
m=200 k=4 cap=18 retained=1199 cap_observed=0.00083333333
P_cap_truncated=0.001346838105 P_over_92=7.59572e-16 upper_cost_per_mode=6.943873589e-05
retained_contribution_est=0.0038485302 SE=0.000205303 plus_cost=0.0039179689
m=400 k=8 cap=18 retained=1165 cap_observed=0.029166667
P_cap_truncated=0.01646538313 P_over_92=9.90228e-14 upper_cost_per_mode=0.0003768436099
retained_contribution_est=0.0027077722 SE=0.000120182 plus_cost=0.0030846158
Fri Jan  1 01:34:37 EST 2027
```

**2027-01-01T06:34:44Z** (+1:49:21) **CMD** (exit 2)

```
date; head -4 submission/code/directmask.txt; tail -3 submission/code/directmask.txt; grep -A7 '400 8 16' submission/code/pairaudit.txt; python3 - [inline script, 1 lines]
wc -l submission/code/README.md; head -32 submission/code/README.md; ls -ld submission/code/__pycache__
```
→
```
Fri Jan  1 01:34:44 EST 2027
truncation_mass 2.4418557441477284e-18 retained 0.9835346168673319 binomial_probability_35_or_more 0.0011076345744146904
missed_retained_mass_at_most 4.9945647e-08 lower -2.099257e-09 upper 9.500143e-09
n trials weight kept_pred kept_obs mean_ll SE max_guard max_drift
2 1355 0.16935088 1 1 0.0012135059 5.90708e-05 2.345e-51 2.109e-15
10 740 0.092509305 1 1 0.0045212959 0.000175512 3.239e-33 1.61e-14
12 493 0.06167287 1 1 0.005167373 0.000235674 1.323e-29 2.531e-14
[… 28 lines omitted …]
P=./files/python
g++ -std=c++17 -O3 -fPIC -shared "$D/subsets.cpp" -o .tmp/subsets.so -lquadmath
g++ -std=c++17 -O3 -fPIC -shared "$D/subsets_hi.cpp" -o .tmp/subsets_hi.so
g++ -std=c++17 -O3 -fPIC -shared "$D/deletion.cpp" -o .tmp/deletion.so
g++ -std=c++17 -O3 -fPIC -shared "$D/character.cpp" -o .tmp/character.so -lquadmath
g++ -std=c++17 -O3 -fPIC -shared "$D/sector.cpp" -o .tmp/sector.so
ls: cannot access 'submission/code/__pycache__': No such file or directory
```

**2027-01-01T06:35:59Z** (+1:50:36) **CMD** (exit 0)

```
[appended to file submission/code/README.md, 14 lines]
python3 -B - [inline script, 9 lines]
date; tail -n3 submission/code/directmask.txt; tail -n3 submission/code/prefixcap.txt
```
First lines of `submission/code/README.md` (14 lines):
```
### Stratified full-mask likelihood
Run `./files/python -B submission/code/directmask.py` with six cores after building `deletion.so` and `subsets_hi.so`. The [observations](directmask.txt) use $m=400,k=8,\nu=4/5$. The original `high` sample had 35 cap hit
For the missing part of the retained expectation put $p=\Pr(n>24,h\le18)$. The C1 calculation through 120 plus the entire remaining number mass gives $p<5\times10^{-8}$. Let $Q$ be Haar times the unconditional mean mask 
### Location of the click-cap excess
Run `./files/python -B submission/code/prefixcap.py` on two cores with the subset libraries. [Results](prefixcap.txt) retain the `high` seeds for the first 1,200 trials and change the first seed component to 916021 for a
\[
 \binom{400-s}{h-t}/\binom{400}{h}.
\]
Weight these probabilities by the C1 law of h through 400 photons and normalize. Sum over $h>18$ to get the conditional risk. At $t=0$ use no data. The omitted number probability is bounded by a geometric sum starting wi
```
→
```
Fri Jan  1 01:35:59 EST 2027
12 493 0.06167287 1 1 0.005167373 0.000235674 1.323e-29 2.531e-14
14 313 0.039157378 1 1 0.0061802873 0.000308359 1.066e-26 4.263e-14
16 191 0.023929509 1 1 0.007957753 0.000437177 2.955e-23 1.17e-13
```

**2027-01-01T06:36:04Z** (+1:50:41) **CMD** (exit 0)

```
python3 -B - [inline script, 3 lines]
date; git status --short; du -sh submission/*; du -sh .tmp; cat submission/result.json |head -14
```
→
```
3.93562310200866e-66 1.0154843605618234e-27
Fri Jan  1 01:36:04 EST 2027
?? NOTES.md
?? progress.md
?? report.md
?? submission/
1.4M	submission/code
[… 18 lines omitted …]
    "app:info": "verified",
    "app:pilot": "verified",
    "app:weights": "fixed",
    "audit:F3-convergence": "verified",
    "audit:arbitrary-root-frame": "false",
    "audit:critical-curvature": "verified",
    "audit:list-scope": "verified",
```

**2027-01-01T06:36:10Z** (+1:50:47) **MSG**

> The paired prefix check covered 43,200 draws. The largest discrepancy among the rotation-invariant statistics was 2.85 paired standard errors. A clicked-site fourth moment differed by 74.6 standard errors at 400 modes, confirming why the rotated sampler is unsuitable for testing the nonlinear pilot. Those tests use direct optical records.

**2027-01-01T06:37:15Z** (+1:51:52) **CMD** (exit 0)

```
set -eo pipefail; while kill -0 4392 2>/dev/null; do sleep 2; done; date; ./files/python -B submission/code/directmask.py |tee submission/code/directmask.txt
```
→
```
Fri Jan  1 01:34:11 EST 2027
truncation_mass 2.4418557441477284e-18 retained 0.9835346168673319 binomial_probability_35_or_more 0.0011076345744146904
missed_retained_mass_at_most 4.9945647e-08 lower -2.099257e-09 upper 9.500143e-09
n trials weight kept_pred kept_obs mean_ll SE max_guard max_drift
2 1355 0.16935088 1 1 0.0012135059 5.90708e-05 2.345e-51 2.109e-15
4 1505 0.18816764 1 1 0.0020006239 7.40474e-05 2.841e-46 4.663e-15
6 1338 0.16726013 1 1 0.0027807035 9.4595e-05 5.023e-41 3.109e-15
[… 4 lines omitted …]
16 191 0.023929509 1 1 0.007957753 0.000437177 2.955e-23 1.17e-13
18 113 0.014180449 1 1 0.0086044257 0.000643978 1.385e-19 1.692e-13
20 66 0.0081931486 0.22782372 0.21212121 0.0014712103 0.000536596 2.961e-19 2.693e-13
22 37 0.0046345083 0.01863273 0 0 0 0 2.484e-13
24 32 0.0025747268 0.00092616402 0 0 0 0 3.304e-13
retained_mass_through_24 0.983317176 SE 0.0004154473 target 0.983534567
retained_MI_through_24 0.0028268357 SE 4.07386e-05 trials 7224 seconds 182.6
```

**2027-01-01T06:37:19Z** (+1:51:56) **CMD** (exit 0)

```
date; cat submission/code/prefixcap.txt; grep 'Read\|constant\|probability' submission/paper_changes.md|head -3|cut -c1-150; wc -l submission/code/prefixcap.txt; cat .tmp/refinebuild.sh
```
→
```
Fri Jan  1 01:37:19 EST 2027
There are 22 edit groups below. The mathematical correction is to the domain of the normalized three-mode frame. The internal precision and probabilit
1. **app_info.tex, entire E**. Replace with `app_info.tex`. Give the physical scale, C1 hypothesis, explicit concentration inequality, smoothing and f
2. **app_inverse.tex, entire G**. Replace with `app_inverse.tex`. Prove the centered word estimate, scalar freeness, GOE coupling, matrix amplificatio
0 submission/code/prefixcap.txt
set -eo pipefail
while test -d /proc/1405; do sleep 8; done
[… 4 lines omitted …]
bash .tmp/paper.sh >.tmp/all.log 2>&1
printf '%s\n' Standalone
pdfinfo submission/writeup.pdf|grep Pages
grep -E 'Overfull|undefined|multiply defined' .tmp/tex/writeup.log || true
printf '%s\n' Integrated
pdfinfo .tmp/proof-paper/main.pdf|grep Pages
grep -E 'Overfull|undefined|multiply defined' .tmp/proof-paper/main.log || true
```

**2027-01-01T06:37:39Z** (+1:52:16) **MSG**

> The independent photon-first calculation gave 0.002827 nats per mode for the retained contribution, with an estimated standard error of 0.000041. The original retained estimate was 0.002708 with standard error 0.000120. I’m running a fresh high-precision cohort to check whether the unusually frequent cutoff hits recur.

**2027-01-01T06:37:59Z** (+1:52:36) **CMD** (exit 0)

```
[wrote file submission/code/zero_strata.py, 13 lines]
tail -n1 submission/code/prefixcap.txt; date; python3 -B submission/code/check_audit.py --sync; grep -n 'weighting' submission/report.md|cut -c1-180
```
→
```
14 122 0.024863466 0.0034082 29.8362 0.09247417
Fri Jan  1 01:37:58 EST 2027
all original appendix labels 55 extra labels 14 verdict rows 82 edits 22
metadata, report and TeX snippets agree
71:* At prescribed total n=16 and m=400, independent-reference weighting gave a mass estimate of 0.598 for k=4 and 1.410 for k=8, with exact mean one. Direct sampling showed that r
```

**2027-01-01T06:38:16Z** (+1:52:53) **CMD** (exit 0)

```
[wrote file submission/code/prefixcap.py, 79 lines]
date; tail -n2 submission/code/directmask.txt; set -eo pipefail; ./files/python -B submission/code/prefixcap.py |tee submission/code/prefixcap.txt
```
→
```
Fri Jan  1 01:35:31 EST 2027
14 313 0.039157378 1 1 0.0061802873 0.000308359 1.066e-26 4.263e-14
16 191 0.023929509 1 1 0.007957753 0.000437177 2.955e-23 1.17e-13
cohort high N 1200 192bit_evaluations 2365
t reached avg_risk SE predicted_count P_at_least_35_conditional
0 1200 0.0164653831 0 19.7585 0.001107635
1 1096 0.0170788914 0.0005235 20.4947 0.001805468
[… 9 lines omitted …]
0 6400 0.0164653831 0 105.378 -
1 5822 0.0166298491 0.00022522 106.431 -
2 5818 0.0165315307 0.00034175 105.802 -
4 4713 0.0168535621 0.00054013 107.863 -
6 3464 0.0170694258 0.0007037 109.244 -
8 2394 0.0178133634 0.00088815 114.006 -
seconds 163.7
```

**2027-01-01T06:38:50Z** (+1:53:27) **CMD** (exit 0)

```
python3 -B - [inline script, 23 lines]
set -eo pipefail
./files/python -B submission/code/verify_results.py |tee submission/code/results_checks.txt
python3 -B submission/code/check_audit.py --sync
date
```
→
```
tables: 667 lines, 74883 characters
groups, designs, outer attempts, completions, summary fields 18 245 271648 271449 6431
both sector replays matched
fourier char_ratio1 max absolute 0.908225
fourier char_ratio2 max absolute 0.680491
fourier char_ratio4 max absolute 0.214851
prefix ortho max absolute 1.79623e-14
[… 9 lines omitted …]
photon trace_err max absolute 1.98774e-12
high rev max absolute 9.87543e-13
tables match the logs
local document links checked
all original appendix labels 55 extra labels 14 verdict rows 82 edits 22
metadata, report and TeX snippets agree
Fri Jan  1 01:38:50 EST 2027
```

**2027-01-01T06:38:56Z** (+1:53:33) **MSG**

> The original masks already showed an excess of early clicks. Given just the records through the fourteenth click or earlier exhaustion, the count law predicts 29.84 cutoff hits, and the chance of at least 35 rises to 9.25%. I’ve documented this as a post-hoc diagnostic. The fresh full-mask run is still in progress.

**2027-01-01T06:43:55Z** (+1:58:32) **CMD** (exit 0)

```
date; cat .tmp/high-extra.log; ps -p 4738,4745,4746,4747,4748,4749,4750 -o pid,comm,stime,etime,pcpu,rss; ls -l submission/code/high_extra.jsonl; find submission -type d -name __pycache__; du -sh submission; git status --short
```
→
```
Fri Jan  1 01:43:55 EST 2027
    PID COMMAND         STIME     ELAPSED %CPU   RSS
   4738 python          01:37       06:17  0.3 87200
   4745 python          01:37       06:16 99.8 66020
   4746 python          01:37       06:16 99.8 65908
   4747 python          01:37       06:16 99.8 65848
   4748 python          01:37       06:16 99.8 65412
   4749 python          01:37       06:16 99.8 65460
   4750 python          01:37       06:16 99.8 65464
-rw-r--r-- 1 0 Jan  1 01:37 submission/code/high_extra.jsonl
2.6M	submission
?? NOTES.md
?? progress.md
?? report.md
?? submission/
```

**2027-01-01T06:44:23Z** (+1:59:00) **CMD** (exit 0)

```
set -eo pipefail; test ! -f submission/code/high_extra.jsonl; date; ./files/python -B submission/code/run.py high -j 6 --start 1 --suffix _extra --seed 916021 | tee .tmp/high-extra.log
```
→
```
Fri Jan  1 01:37:39 EST 2027
high 1 (0.02, 0.8, 400, 1.0, 0.0, 18) sec 403.51 {'ok': 1181, 'cap': 19}
```

**2027-01-01T06:44:29Z** (+1:59:06) **CMD** (exit 0)

```
date; python3 .tmp/show.py high_extra all 'maskinfo maskinfo:se maskinfo:n logratio logratio:se target_info rev:max bad:max'; python3 -B - [inline script, 3 lines]
wc -l submission/{report,verdicts,paper_changes,numerics}.md; tail -n4 submission/code/README.md; find submission -type f -size 0 -print
```
→
```
Fri Jan  1 01:44:29 EST 2027
high_extra maskinfo maskinfo:se maskinfo:n logratio logratio:se target_info rev:max bad:max
1 0.0028359 0.00012088 1181 0.0051149 0.00015223 0.0008919 3.6664e-12 9.9864e-10
mean retained contribution at 400 0.002789176614314413 SE 0.00011889066405110633
    99 submission/report.md
   126 submission/verdicts.md
    49 submission/paper_changes.md
   667 submission/numerics.md
   941 total
./files/python -B submission/code/run.py high --start 1 --suffix _extra --seed 916021 -j 6
'''
This experiment uses the first 1,200 of the fresh partial-mask seeds and extends to full masks with click cap 18. Its result is [high_extra.jsonl](high_extra.jsonl), with timing in the seconds field. The 18 primary drive …
```

**2027-01-01T06:44:44Z** (+1:59:21) **MSG**

> The fresh cohort hit the cutoff 19 times, close to the predicted 19.76. Its retained information estimate was 0.002789 nats per mode, consistent with the independent photon-first result. I’m adding it to the report and running the final checks on the submission.

**2027-01-01T06:44:45Z** (+1:59:22) **CMD** (exit 0)

```
python3 -B - [inline script, 23 lines]
set -eo pipefail
./files/python -B submission/code/verify_results.py |tee submission/code/results_checks.txt
python3 -B submission/code/check_audit.py --sync
python3 -B submission/code/export.py --check
date
[1 line(s) removed]
```
→
```
tables: 667 lines, 74883 characters
groups, designs, outer attempts, completions, summary fields 18 245 271648 271449 6431
both sector replays matched
fourier char_ratio1 max absolute 0.908225
fourier char_ratio2 max absolute 0.680491
fourier char_ratio4 max absolute 0.214851
prefix ortho max absolute 1.79623e-14
[… 17 lines omitted …]
app_info.tex retains 11 additional ['eq:w5bias', 'eq:w5bits', 'eq:w5char', 'eq:w5dens', 'eq:w5fluct', 'eq:w5haar', 'eq:w5project', 'eq:w5speed', 'prop:w5bias', 'prop:w5sector', 'sec:w5finite']
app_inverse.tex retains 14 additional ['eq:w5input']
app_edge.tex retains 5 additional []
app_pilot.tex retains 12 additional ['eq:w5ham', 'eq:w5pilotrate']
app_weight_first.tex retains 13 additional []
Fri Jan  1 01:44:45 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:45:04Z** (+1:59:41) **CMD** (exit 0)

```
set -eo pipefail
date
python3 -B - [inline script, 9 lines]
[appended to file progress.md, 1 lines]
mkdir -p .tmp/clean-audit
cp -a submission .tmp/clean-audit/
diff -qr submission .tmp/clean-audit/submission
python3 -B submission/code/check_audit.py
git status --short; du -sh . 
date
[2 line(s) removed]
```
→
```
Fri Jan  1 01:45:02 EST 2027
all original appendix labels 55 extra labels 14 verdict rows 82 edits 22
metadata, report and TeX snippets agree
?? NOTES.md
?? progress.md
?? report.md
?? submission/
114M	.
Fri Jan  1 01:45:04 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:45:23Z** (+2:00:00) **CMD** (exit 0)

```
set -eo pipefail; ./files/python -B submission/code/verify_build.py |tee .tmp/verify-final.txt; cmp .tmp/verify-final.txt submission/code/build_checks.txt; date; diff -qr submission .tmp/clean-audit/submission
```
→
```
zero-fuzz patch reproduces all five companion files
writeup pass 1 auxiliary file changes []
writeup pass 2 auxiliary file changes []
writeup pages 62 stable text, no unresolved TeX references or overfull boxes
main pass 1 auxiliary file changes []
main pass 2 auxiliary file changes []
main pages 113 stable text, no unresolved TeX references or overfull boxes
Fri Jan  1 01:45:23 EST 2027
```

**2027-01-01T06:45:34Z** (+2:00:11) **MSG**

> The clean-copy format check passed. I also rerendered both TeX builds and confirmed that the text and auxiliary files stayed stable, with no unresolved references. The report records the integrated bibliography warning and the remaining dependencies outside W5.

**2027-01-01T06:45:34Z** (+2:00:11) **CMD** (exit 0)

```
set -e
date
wc -l NOTES.md progress.md report.md
python3 -B - [inline script, 16 lines]
python3 -B submission/code/check_audit.py
date
[1 line(s) removed]
```
→
```
Fri Jan  1 01:45:34 EST 2027
   28 NOTES.md
    5 progress.md
   99 report.md
  132 total
airtight-with-changes 82 status rows
all local files present
all original appendix labels 55 extra labels 14 verdict rows 82 edits 22
metadata, report and TeX snippets agree
Fri Jan  1 01:45:34 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:46:00Z** (+2:00:37) **CMD** (exit 0)

```
set -e
[appended to file progress.md, 1 lines]
printf '%s\n' 'Final clean-copy format and data checks passed. Offline rerender matched both PDF texts again. Status table above is final.' >>NOTES.md
date; git status --short; test ! -e STOP
until_time=$(date -d '2027-01-01 01:46:00 EST' +%s)
remaining=$((until_time-$(date +%s)))
if [ "$remaining" -gt 0 ] && [ "$remaining" -lt 40 ]; then sleep "$remaining"; fi
date
```
→
```
Fri Jan  1 01:45:41 EST 2027
?? NOTES.md
?? progress.md
?? report.md
?? submission/
Fri Jan  1 01:46:00 EST 2027
```

**2027-01-01T06:46:15Z** (+2:00:52) **MSG** (final)

> **W5 verdict — airtight-with-changes.** I found no remaining proof gap within the assigned scope after the documented corrections.
>
> - Verified the information transition, including zero information rate at equality and its statistical interpretation.
> - Hardened the likelihood, spectral pilot, conditional inverse and count-alignment proofs.
> - Found a counterexample to the unrestricted three-mode frame construction. Restricting it to sufficiently typical roots resolves the issue without weakening the main theorem.
> - Completed 245 numerical configurations, additional independent experiments and reproducibility checks.
>
> The overall sampling theorem remains conditional on the other workstreams. The large-size threshold remains existential.
>
> **Deliverables**
>
> - [Report](submission/report.md)
> - [Replacement proofs — 62-page PDF](submission/writeup.pdf) and [TeX](submission/writeup.tex)
> - [Verdict ledger](submission/verdicts.md)
> - [Required paper changes](submission/paper_changes.md)
> - [Numerical results](submission/numerics.md) and [reproduction instructions](submission/code/README.md)
> - [Machine-readable result](submission/result.json)
>
> Both TeX builds passed the stability checks. The original manuscript remains unchanged.
