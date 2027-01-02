# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2027-01-01 04:45:23Z, end 2027-01-01 06:47:29Z (UTC; 2.04 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2027-01-01T04:45:31Z** (+0:00:08) **MSG**

> I’ll start from the paper’s formulas and record the derivation before opening the old C++. Then I’ll build an independent certificate, audit its coverage, and check the analytic endpoint against the computational boundary. All paper material will stay local.

**2027-01-01T04:45:35Z** (+0:00:12) **CMD** (exit 0)

```
nl -ba files/paper/app_spin.tex; wc -l files/paper/*tex; ls -la files/paper; ./files/python -c 'import flint; print(flint.__version__)'; ls /usr/include/*mp*; ldconfig -p | grep -Ei 'mpfi|arb|flint|mpfr|gmp'; cat /proc/self/status | grep Cp …
```
→
```
     1	\section{An explicit open set on the informative side}\label{app:spin}
     2	All scalar definitions here are at the \emph{limiting} target of F8 with $\beta>1$. Let $F_c$ be $F$ of W7 up to $x_*$ and its tangent continuation above $x_*$. Use $I_b$ of Appendix~\ref{sec:rates} at total densi …
     3	\[
     4	 H_\varphi=(e^{i\varphi}a_1^\dagger a_2+e^{-i\varphi}a_2^\dagger a_1)/2,\quad
     5	 N=N_1+N_2,\qquad
     6	 G(\Delta,\sigma)=\max_\varphi\E\log\tr(\varpi_i^{\otimes2}e^{\Delta N+\sigma H_\varphi}).
     7	\]
[… 232 lines omitted …]
/usr/include/libdmmp:
libdmmp.h
	libmpfr.so.6 (libc6,x86-64) => /lib/x86_64-linux-gnu/libmpfr.so.6
	libgmp.so.10 (libc6,x86-64) => /lib/x86_64-linux-gnu/libgmp.so.10
Cpus_allowed:	0000f000,0000f000
Cpus_allowed_list:	12-15,44-47
lrwxrwxrwx 1 36 Dec 31 23:45 files/python -> <path>
```

**2027-01-01T04:45:46Z** (+0:00:23) **CMD** (exit 0)

```
mkdir -p submission/code .tmp/home .tmp/cache; export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1; ./files/python -m venv --system-site-packages .tmp/venv && .tmp/venv/bin/python -m pip install --no-cach …
```
→
```
Collecting python-flint
  Downloading python_flint-0.9.0-cp310-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl.metadata (23 kB)
Downloading python_flint-0.9.0-cp310-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl (10.1 MB)
   ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━ 10.1/10.1 MB 43.6 MB/s eta 0:00:00
Installing collected packages: python-flint
Successfully installed python-flint-0.9.0
[notice] A new release of pip is available: 25.0.1 -> 26.3.1
[notice] To update, run: .tmp/venv/bin/python -m pip install --upgrade pip
```

**2027-01-01T04:46:16Z** (+0:00:53) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; .tmp/venv/bin/python - [inline script, 2 lines]
find .tmp/venv -name 'libflint*' -o -name 'arb.h'; find /usr/ "$CONDA_PREFIX" -name 'gmp.h' -o -name 'mpfr.h' -o -name 'arb.h' 2>/dev/null; lscpu | head -35; cat files/paper/app_status.tex; rg -n 'x_\*|lem:W6' files/paper/{app_edge,app_tran …
```
→
```
Thu Dec 31 23:45:59 EST 2026
<module 'flint' from '.tmp/venv/lib/python3.12/site-packages/flint/__init__.py'> 0.9.0 3.6.0 pretty = True      # pretty-print repr() output
unicode = False    # use unicode characters in output
prec = 53          # real/complex precision (in bits)
dps = 15           # real/complex precision (in digits)
cap = 10           # power series precision
threads = 1        # max number of threads used internally
[… 82 lines omitted …]
\bottomrule
\end{tabular}
\end{table}
files/paper/app_weight.tex:60:At the limiting $x$ one has $f_0'(x)=\log a$, $0<x<x_*<\rho$, and writing $C_+=x+\E(n_i^2+|s_i|^2)$, $B_p=x(1+x/p)$, $G=1/l_2-d_2$,
files/paper/app_edge.tex:16:Its sign is that of $\chi-(2x^2+3\alpha x+\alpha)/[(2-\alpha)x^2+\alpha x]$. The ratio subtracted is strictly decreasing (the derivative numerator is $\alpha(3\alpha-4)x^2-2\alpha(2-\alpha)x-\ …
files/paper/app_edge.tex:18:\begin{plemma}{W6}{Haar edge and traces}\label{lem:W6}
files/paper/app_edge.tex:26:\pf A direct reduction to F7 avoids a log-coefficient concentration argument. For $0<x<x_*$ use the two centered real matrices
```

**2027-01-01T04:46:28Z** (+0:01:05) **MSG**

> I’ve located the physical inputs in F1, F8, W1 and W7. The certificate has two distinct boundary issues. The corner near zero spin needs a derivative test, while very small \(a/q\) needs an analytic estimate. I’ve also installed python-flint locally for the independent arithmetic.

**2027-01-01T04:46:28Z** (+0:01:05) **CMD** (exit 0)

```
[wrote file NOTES.md, 12 lines]
[wrote file progress.md, 2 lines]
```
First lines of `NOTES.md` (12 lines):
```
# W3 running verdicts
| Target | State |
| --- | --- |
| W8 / thm:spin and eq:spin | derivation in progress |
| Optical trial, click trace, scaled row | checking algebra independently before looking at C++ |
| Chart 0 derivative corner | test design |
| Groups 0, 1, 2 | independent implementation pending |
| Analytic end | pending |
| Expression map | C++ unopened |
[1 line(s) removed]
```
→
```
Thu Dec 31 23:46:28 EST 2026
\section{The spectral gap and its rates}\label{app:edge}
The next results are useful even without an algorithm for the final weights. Throughout this appendix $\beta>1$. Fix a prefix fraction $0<f\le1$ with $f\beta>1$. Set $W=1,0,\omega$ on clicked, dark and unread sites, with …
Define for $x>0$
\[
 y=\sqrt{x/(\alpha+x)},\quad
 d_1=\frac{z}{1-z},\quad d_2=\frac{\omega z}{1-\omega z},\,
[… 81 lines omitted …]
<path>
<path>
<path>
<path>
<path>
<path>
<path>
```

**2027-01-01T04:47:05Z** (+0:01:42) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; which g++ clang++; cat .tmp/venv/lib/python3.12/site-packages/python_flint-0.9.0.dist-info/METADATA | he …
```
→
```
Thu Dec 31 23:47:05 EST 2026
/usr/bin/g++
Metadata-Version: 2.4
Name: python-flint
Version: 0.9.0
Summary: Bindings for FLINT
Author-Email: Fredrik Johansson <<email>>, Oscar Benjamin <<email>>
[… 48 lines omitted …]
small_fock.txt
spin_replay.txt
transfer.py
transfer.txt
trial.py
trial.txt
28M	.tmp
```

**2027-01-01T04:47:16Z** (+0:01:53) **MSG**

> The entropy reduction and the signs of the two trial bounds check out so far. I also found a shorter proof that the trace stays positive at \(v=1\). A single nonnegative term in the phase-zero expansion gives a uniform lower bound, which avoids a separate inverse-thermal argument.

**2027-01-01T04:49:46Z** (+0:04:23) **MSG**

> I’ve checked the scaled measurement row by expanding the two atom terms separately. The logarithmic correction carries exactly one factor of \(m_0\), including on the branch that extracts \(q\). I’ll put the derivation into the replacement appendix before comparing it with the archived code.

**2027-01-01T04:49:46Z** (+0:04:23) **CMD** (exit 0)

```
[wrote file submission/writeup.tex, 213 lines]
date; wc -c submission/writeup.tex
```
→
```
Thu Dec 31 23:49:46 EST 2026
9398 submission/writeup.tex
```

**2027-01-01T04:50:55Z** (+0:05:32) **MSG**

> The replacement now states the physical hypotheses, both entropy bounds and the exact click trace. I’m checking the cancellations needed for stable interval evaluation, particularly where \(t\), \(v\) or \(1-q\) approaches zero.

**2027-01-01T04:50:56Z** (+0:05:33) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 183 lines]
date
```
→
```
Thu Dec 31 23:50:56 EST 2026
```

**2027-01-01T04:51:30Z** (+0:06:07) **MSG**

> The trial and tangent formulas are now derived through the divided-difference bound. One distinction matters for the audit. Bounds using \(P\le w\) need to hold at physical points, while the corner derivative calculation must enclose the full path it differentiates, including points outside the physical set.

**2027-01-01T04:51:30Z** (+0:06:07) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 84 lines]
date; wc -c submission/writeup.tex; sha256sum submission/writeup.tex; cat .tmp/flint-3.6.0/src/arb_types.h | head -80; cat .tmp/flint-3.6.0/src/arf_types.h | head -80
```
→
```
Thu Dec 31 23:51:30 EST 2026
19984 submission/writeup.tex
11c3eb56626110b599adfa4e0db0df65443ef74dfc8280d35685d93a164e6e28  submission/writeup.tex
/*
    Copyright (C) 2023 Albin Ahlbäck
    This file is part of FLINT.
    FLINT is free software: you can redistribute it and/or modify it under
[… 98 lines omitted …]
typedef arf_interval_struct arf_interval_t[1];
typedef arf_interval_struct * arf_interval_ptr;
typedef const arf_interval_struct * arf_interval_srcptr;
#ifdef __cplusplus
}
#endif
#endif /* ARF_TYPES_H */
```

**2027-01-01T04:51:47Z** (+0:06:24) **CMD** (exit 0)

```
[appended to file NOTES.md, 2 lines]
sed -n '1,150p' .tmp/flint-3.6.0/src/arb.h; rg -n '(get_ubound|get_lbound|get_abs_ubound|get_mag|is_positive|is_negative|add_error|arb_min|arb_max|is_nonnegative|arb_union)' .tmp/flint-3.6.0/src/arb.h; rg -n '(mag_(fast_|)(add|mul|sub|set|e …
```
First lines of `NOTES.md` (2 lines):
```
23:51 EST. Pre-comparison derivation from paper inputs and printed mathematics through both trials, exact click trace, all row and outside terms and every domain recorded in first 19,984 bytes of submission/writeup.tex, 
```
→
```
/*
    Copyright (C) 2014 Fredrik Johansson
    This file is part of FLINT.
    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
[… 218 lines omitted …]
	libmpfr-be332c05.so.6.2.2 => .tmp/venv/lib/python3.12/site-packages/python_flint.libs/libmpfr-be332c05.so.6.2.2 (0x00007f8c8f5f4000)
	libgmp-e0c82b6b.so.10.5.0 => .tmp/venv/lib/python3.12/site-packages/python_flint.libs/libgmp-e0c82b6b.so.10.5.0 (0x00007f8c8f54d000)
	libm.so.6 => /lib/x86_64-linux-gnu/libm.so.6 (0x00007f8c8f459000)
	libpthread.so.0 => /lib/x86_64-linux-gnu/libpthread.so.0 (0x00007f8c8f454000)
	libc.so.6 => /lib/x86_64-linux-gnu/libc.so.6 (0x00007f8c8f22b000)
	/lib64/ld-linux-x86-64.so.2 (0x00007f8c903d8000)
Thu Dec 31 23:51:47 EST 2026
```

**2027-01-01T04:52:04Z** (+0:06:41) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; rg -n 'arf_clear|ARF_HAS_PTR|arf_get_d|arf_get_mag|arf_set_mag' .tmp/flint-3.6.0/src/arf.h; sed -n '170,212p'  …
```
→
```
97:#define ARF_HAS_PTR(x) ((x)->size > ((2 << 1) + 1))
140:        if (ARF_HAS_PTR(x))           \
174:            if (!ARF_HAS_PTR(x))                            \
197:void arf_clear(arf_t x);
981:    arf_clear(t);
993:    arf_clear(t);
1007:    arf_clear(t);
[… 64 lines omitted …]
}
ls: cannot access '<path>': No such file or directory
g++ (Ubuntu 11.4.0-1ubuntu1~22.04.3) 11.4.0
Copyright (C) 2021 Free Software Foundation, Inc.
This is free software; see the source for copying conditions.  There is NO
warranty; not even for MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
Thu Dec 31 23:52:04 EST 2026
```

**2027-01-01T04:52:44Z** (+0:07:21) **CMD** (exit 0)

```
[wrote file submission/code/balls.hpp, 105 lines]
[wrote file .tmp/build, 4 lines]
chmod +x .tmp/build
[wrote file .tmp/t.cpp, 11 lines]
.tmp/build .tmp/t.cpp -o .tmp/t && .tmp/t; date
```
→
```
3.6.0
9304082.834 +/- 7.4473e-6
66.1035 ns
Thu Dec 31 23:52:44 EST 2026
```

**2027-01-01T04:53:50Z** (+0:08:27) **MSG**

> The mathematical specification is recorded, including the chart seams and the exact function for the derivative test. I’ve linked the new verifier to the Arb library distributed with python-flint. The archived C++ remains unopened so it can’t influence the implementation.

**2027-01-01T04:53:50Z** (+0:08:27) **CMD** (exit 0)

```
[wrote file submission/code/models.hpp, 200 lines]
sed -i 's/            j.s=p;j.d=q;/            Ball old=j.v;j.s=p;j.d=q;/;s/j.v.addmul(b,q-j.d);.*/j.v.addmul(b,old);/' submission/code/models.hpp
[wrote file .tmp/t2.cpp, 11 lines]
.tmp/build .tmp/t2.cpp -o .tmp/t2 && .tmp/t2; date
```
→
```
In file included from .tmp/t2.cpp:1:
submission/code/models.hpp: In function ‘w3::Model w3::operator/(const w3::Model&, long int)’:
submission/code/models.hpp:72:68: error: ambiguous overload for ‘operator/’ (operand types are ‘w3::Ball’ and ‘long int’)
   72 | inline Model operator/(const Model&a,long n){return scale(a,Ball(1)/n);}
      |                                                             ~~~~~~~^~
      |                                                             |       |
      |                                                             |       long int
[… 184 lines omitted …]
submission/code/models.hpp:54:14: note: candidate: ‘w3::Model w3::operator-(const w3::Model&, const w3::Model&)’
   54 | inline Model operator-(const Model&a,const Model&b){
      |              ^~~~~~~~
submission/code/models.hpp:65:14: note: candidate: ‘w3::Model w3::operator-(long int, const w3::Model&)’
   65 | inline Model operator-(long a,const Model&b){return (-b)+a;}
      |              ^~~~~~~~
Thu Dec 31 23:53:50 EST 2026
```

**2027-01-01T04:53:56Z** (+0:08:33) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; sed -i 's/^    Model(const Ball/    explicit Model(const Ball/' submission/code/models.hpp; .tmp/build .tmp/t2 …
```
→
```
100917.7852 +/- 5.7880e+4
2139.64 ns per product
1.000000000 +/- 8.8818e-16
0.5000000000 +/- 8.8818e-16
0.1666666667 +/- 8.8819e-16
1.015789040 +/- 8.8829e-16
0.5105397609 +/- 8.8829e-16
[… 43 lines omitted …]
0.2176488612 +/- 6.9130e-19
0.06315736266 +/- 2.3463e-18
0.01391171695 +/- 5.1424e-18
0.05229674914 +/- 1.1741e-20
0.005295413174 +/- 4.0735e-21
0.0005165355974 +/- 9.2556e-22
Thu Dec 31 23:53:56 EST 2026
```

**2027-01-01T04:55:12Z** (+0:09:49) **MSG**

> The Arb Taylor-model arithmetic compiles and runs. I’m adding the site integral and the two corner derivatives next. The coverage audit will read the accepted boxes independently and check their exact dyadic boundaries, so a missing or duplicated region can’t pass on leaf counts alone.

**2027-01-01T04:55:12Z** (+0:09:49) **CMD** (exit 0)

```
[wrote file submission/code/dual.hpp, 49 lines]
[wrote file submission/code/optics.hpp, 229 lines]
date
```
→
```
Thu Dec 31 23:55:12 EST 2026
```

**2027-01-01T04:55:57Z** (+0:10:34) **MSG**

> I’ve implemented the optical formulas and automatic differentiation over Arb. The next tests will exercise boxes that touch \(s_-=0\), \(t=0\) or the chart seam. Those are where a valid pointwise formula can still fail as an interval enclosure.

**2027-01-01T04:56:01Z** (+0:10:38) **CMD** (exit 1)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; ls -lh .tmp/check*; tail -5 .tmp/test1.log; wc -l submission/code/*.hpp; head -15 .tmp/test1.log
```
→
```
Thu Dec 31 23:56:01 EST 2026
-rw-r--r-- 1 1.6K Dec 31 23:55 .tmp/check.cpp
tail: cannot open '.tmp/test1.log' for reading: No such file or directory
  105 submission/code/balls.hpp
  112 submission/code/bounds.hpp
   49 submission/code/dual.hpp
  200 submission/code/models.hpp
  229 submission/code/optics.hpp
  695 total
head: cannot open '.tmp/test1.log' for reading: No such file or directory
```

**2027-01-01T04:56:03Z** (+0:10:40) **CMD** (exit 0)

```
[wrote file submission/code/bounds.hpp, 112 lines]
[wrote file .tmp/check.cpp, 29 lines]
.tmp/build .tmp/check.cpp -o .tmp/check && .tmp/check 1 > .tmp/test1.log && cat .tmp/test1.log
```
→
```
g3 + 0.00781 0.00195 0.00781 C U -0.0533425 -0.03057 E 0.0451 (-0.113) n 84, kept 0 59.29 ms
g3 + 0.258 0.00195 0.00781 C U -0.106201 -0.0512428 E 0.0408 (-0.165) n 84, kept 0 57.79 ms
g3 + 0.508 0.00195 0.00781 C U -0.167253 -0.0832051 E 0.0425 (-0.232) n 84, kept 0 57.70 ms
g3 + 0.883 0.00195 0.00781 C U -0.3193 -0.172686 E 0.0231 (-0.384) n 84, kept 0 57.45 ms
g3 + 0.992 0.00195 0.00781 C U -0.374406 -0.217315 E 0.0169 (-0.445) n 84, kept 0 57.17 ms
g0 - 0.0312 0.0938 0.0312 FT U 0.120332 0.120332 E 0.124 (-0.015) n 77, kept 0 14.18 ms
g0 - 0.0312 0.0938 0.531 FT U 0.0483905 0.0483905 E 0.0512 (-0.00926) n 77, kept 0 14.51 ms
[… 91 lines omitted …]
g2 ! 0.0312 1.3e-18 0.969 positive reciprocal n 0, kept 0 13.68 ms
g2 ! 0.281 1.3e-18 0.0312 positive reciprocal n 0, kept 0 13.46 ms
g2 ! 0.281 1.3e-18 0.969 positive reciprocal n 0, kept 0 13.41 ms
g2 ! 0.0312 5.08e-21 0.0312 positive reciprocal n 0, kept 0 15.16 ms
g2 ! 0.0312 5.08e-21 0.969 positive reciprocal n 0, kept 0 15.15 ms
g2 ! 0.281 5.08e-21 0.0312 positive reciprocal n 0, kept 0 15.20 ms
g2 ! 0.281 5.08e-21 0.969 positive reciprocal n 0, kept 0 14.94 ms
```

**2027-01-01T04:56:26Z** (+0:11:03) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 22 lines]
.tmp/build .tmp/check.cpp -o .tmp/check && .tmp/check 1 > .tmp/test2.log; date; head -20 .tmp/test2.log; tail -30 .tmp/test2.log
```
→
```
Thu Dec 31 23:56:26 EST 2026
g3 + 0.00781 0.00195 0.00781 C U -0.0533425 -0.03057 E 0.0451 (-0.113) n 84, kept 0 59.63 ms
g3 + 0.258 0.00195 0.00781 C U -0.106201 -0.0512428 E 0.0408 (-0.165) n 84, kept 0 60.42 ms
g3 + 0.508 0.00195 0.00781 C U -0.167253 -0.0832051 E 0.0425 (-0.232) n 84, kept 0 59.41 ms
g3 + 0.883 0.00195 0.00781 C U -0.3193 -0.172686 E 0.0231 (-0.384) n 84, kept 0 59.14 ms
g3 + 0.992 0.00195 0.00781 C U -0.374406 -0.217315 E 0.0169 (-0.445) n 84, kept 0 58.75 ms
g0 - 0.0312 0.0938 0.0312 FT U 0.120332 0.120332 E 0.124 (-0.015) n 77, kept 0 14.73 ms
[… 37 lines omitted …]
g2 - 0.0312 1.3e-18 0.969 F U inf inf E inf (-1.14e+16) n 430, kept 0 82.28 ms
g2 + 0.281 1.3e-18 0.0312 S U -0.0951348 -0.0951348 E 1.06e-17 (-0.0951) n 430, kept 369 80.95 ms
g2 + 0.281 1.3e-18 0.969 S U -0.0456568 -0.0456568 E 4.28e-18 (-0.0457) n 430, kept 386 81.87 ms
g2 ! 0.0312 5.08e-21 0.0312 positive square root n 0, kept 0 17.48 ms
g2 ! 0.0312 5.08e-21 0.969 positive square root n 0, kept 0 16.69 ms
g2 + 0.281 5.08e-21 0.0312 S U -0.0951658 -0.0951658 E 4.68e-20 (-0.0952) n 479, kept 418 90.75 ms
g2 + 0.281 5.08e-21 0.969 S U -0.0456659 -0.0456659 E 1.88e-20 (-0.0457) n 479, kept 435 90.15 ms
```

**2027-01-01T04:56:52Z** (+0:11:29) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 19 lines]
.tmp/build .tmp/check.cpp -o .tmp/check && .tmp/check 1 > .tmp/test3.log; date; grep '!' .tmp/test3.log; tail -8 .tmp/test3.log
```
→
```
Thu Dec 31 23:56:52 EST 2026
g0 ! 0.781 0.531 0.0312 tail guard n 0, kept 0 2.75 ms
g0 ! 0.781 0.969 0.0312 ball division n 22, kept 0 5.18 ms
g0 ! 0.969 0.0938 0.0312 ball division n 51, kept 0 8.38 ms
g0 ! 0.969 0.531 0.0312 ball division n 43, kept 0 7.43 ms
g0 ! 0.969 0.969 0.0312 ball division n 62, kept 0 9.42 ms
g1 ! 0.781 0.969 0.0312 ball division n 23, kept 0 5.23 ms
[… 4 lines omitted …]
g2 - 0.0312 1.3e-18 0.969 S U 2.78563e-18 2.78563e-18 E 2.92e-18 (-2.99e-19) n 430, kept 389 80.43 ms
g2 + 0.281 1.3e-18 0.0312 S U -0.0951348 -0.0951348 E 1.06e-17 (-0.0951) n 430, kept 369 79.78 ms
g2 + 0.281 1.3e-18 0.969 S U -0.0456568 -0.0456568 E 4.28e-18 (-0.0457) n 430, kept 386 79.76 ms
g2 - 0.0312 5.08e-21 0.0312 S U 2.9898e-20 2.9898e-20 E 3.01e-20 (-7.55e-22) n 479, kept 431 89.45 ms
g2 - 0.0312 5.08e-21 0.969 S U 1.23745e-20 1.23745e-20 E 1.29e-20 (-1.16e-21) n 479, kept 438 89.37 ms
g2 + 0.281 5.08e-21 0.0312 S U -0.0951658 -0.0951658 E 4.68e-20 (-0.0952) n 479, kept 418 88.96 ms
g2 + 0.281 5.08e-21 0.969 S U -0.0456659 -0.0456659 E 1.88e-20 (-0.0457) n 479, kept 435 88.89 ms
```

**2027-01-01T04:57:30Z** (+0:12:07) **MSG**

> The first boundary tests exposed an enclosure problem in the far tail. When a box touched \(q=0\), expanding a reciprocal directly could lose its positive lower bound. I’ve added a bound from \(1-\exp(-T)\ge T/(1+T)\) and am testing how finely the smallest ratio bands need to be split.

**2027-01-01T04:57:37Z** (+0:12:14) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 13 lines]
.tmp/build .tmp/check.cpp -o .tmp/check && for f in 1 .7 .45; do for s in "0 .0625" ".25 .3125" ".9375 1"; do for h in 0x1.4p-68 0x1p-67; do .tmp/check $f 2 0 .015625 0x1p-68 $h $s; done; done; done; date
```
→
```
g2 - 0.00781 3.81e-21 0.0312 S U 1.08177e-21 1.08177e-21 E 1.74e-21 (-7.45e-22) n 387, kept 354 81.18 ms
g2 - 0.00781 5.08e-21 0.0312 S U 3.03203e-21 3.03203e-21 E 3.48e-21 (-8.22e-22) n 386, kept 348 73.92 ms
g2 - 0.00781 3.81e-21 0.281 S U 4.69793e-22 4.69793e-22 E 1.13e-21 (-7.54e-22) n 387, kept 354 74.43 ms
g2 - 0.00781 5.08e-21 0.281 S U 2.04936e-21 2.04936e-21 E 2.57e-21 (-9.04e-22) n 386, kept 349 74.41 ms
g2 + 0.00781 3.81e-21 0.969 S U -6.97553e-23 -6.97553e-23 E 7.3e-22 (-9.31e-22) n 387, kept 356 74.13 ms
g2 - 0.00781 5.08e-21 0.969 S U 1.31698e-21 1.31698e-21 E 2.07e-21 (-1.22e-21) n 386, kept 352 79.77 ms
g2 - 0.00781 3.81e-21 0.0312 S U 3.67365e-22 3.67365e-22 E 1.03e-21 (-7.47e-22) n 530, kept 498 107.04 ms
[… 5 lines omitted …]
g2 - 0.00781 3.81e-21 0.0312 S U 4.54956e-23 4.54956e-23 E 7.05e-22 (-7.47e-22) n 795, kept 763 151.31 ms
g2 - 0.00781 5.08e-21 0.0312 S U 1.00151e-21 1.00151e-21 E 1.57e-21 (-9.33e-22) n 791, kept 753 153.95 ms
g2 + 0.00781 3.81e-21 0.281 S U -3.09262e-22 -3.09262e-22 E 3.53e-22 (-7.56e-22) n 795, kept 763 150.30 ms
g2 - 0.00781 5.08e-21 0.281 S U 4.26559e-22 4.26559e-22 E 1.02e-21 (-9.65e-22) n 791, kept 754 150.51 ms
g2 + 0.00781 3.81e-21 0.969 S U -5.33465e-22 -5.33465e-22 E 2.66e-22 (-9.31e-22) n 795, kept 765 151.08 ms
g2 - 0.00781 5.08e-21 0.969 S U 1.59886e-22 1.59886e-22 E 9.31e-22 (-1.24e-21) n 791, kept 758 150.24 ms
Thu Dec 31 23:57:37 EST 2026
```

**2027-01-01T04:59:05Z** (+0:13:42) **MSG**

> The pilot boxes now pass at both the zero-spin corner and \(H=2^{-68}\) after refinement. I’ll start a wider adaptive run with explicit failure limits, recording each box, its upper bound and which inequality certified it. These pilot results cover only selected boxes.

**2027-01-01T04:59:23Z** (+0:14:00) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; wc -l .tmp/pilot3.run; tail -4 .tmp/pilot3.run; pgrep -a -u "$(id -u)" -x verify | head; .tmp/check .5 3 …
```
→
```
Thu Dec 31 23:59:23 EST 2026
7 .tmp/pilot3.run
unverified group 3 margin upper -0.0631307 [0.00012207,0.000244141] [0.0109253,0.0109558] [0.0310059,0.03125]
unverified group 3 margin upper -0.0630155 [0.00012207,0.000244141] [0.0109558,0.0109863] [0.0310059,0.03125]
unverified group 3 margin upper -0.0630344 [0.000244141,0.000366211] [0.0109558,0.0109863] [0.0310059,0.03125]
unverified group 3 margin upper -0.0630534 [0.000366211,0.000488281] [0.0109558,0.0109863] [0.0310059,0.03125]
3355 .tmp/verify 3 .tmp/pilot3 3 0
g3 + 5e-05 0.0156 0.0312 C U -0.0436725 -0.0253957 E 0.00276 (-0.0467) n 139, kept 0 98.63 ms
g3 + 0.00781 0.0137 0.0234 C U -0.0321795 -0.0248564 E 0.0138 (-0.0576) n 106, kept 0 76.14 ms
g3 + 5e-05 0.0109 0.0312 C U -0.0629299 -0.0273262 E 0.000351 (-0.0634) n 242, kept 0 163.85 ms
```

**2027-01-01T04:59:29Z** (+0:14:06) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; if [[ "$(ps -p 3355 -o args=)" = '.tmp/verify 3 .tmp/pilot3 3 0' ]]; then kill -TERM 3355; fi; date; .tmp/chec …
```
→
```
Thu Dec 31 23:59:28 EST 2026
g3 + 5e-05 0.0156 0.0312 C U -0.0460985 -0.0255066 E 0.000337 (-0.0465) n 242, kept 0 244.09 ms
g3 + 0.000977 0.0154 0.0303 C U -0.0460562 -0.0255043 E 0.000372 (-0.0478) n 242, kept 0 236.88 ms
```

**2027-01-01T04:59:32Z** (+0:14:09) **CMD** (exit 0)

```
[wrote file submission/code/verify.cpp, 188 lines]
.tmp/build submission/code/verify.cpp -o .tmp/verify && export OMP_NUM_THREADS=8 && for g in 3 0 1 2; do n=79; if [[ $g == 3 ]]; then n=3; fi; .tmp/verify $g .tmp/pilot$g $n 0 > .tmp/pilot$g.out 2>.tmp/pilot$g.run; cat .tmp/pilot$g.out; tai …
```
→
```
Terminated
unverified group 3 margin upper -0.0624705 [0,0.00012207] [0.0112,0.0112305] [0.0300293,0.0302734]
unverified group 3 margin upper -0.0627333 [0,0.00012207] [0.0110779,0.0111084] [0.0305176,0.0307617]
unverified group 3 margin upper -0.0627522 [0.00012207,0.000244141] [0.0110779,0.0111084] [0.0305176,0.0307617]
unverified group 3 margin upper -0.0629799 [0,0.00012207] [0.0109863,0.0110168] [0.0307617,0.0310059]
group 0 roots 56 visits 138 leaves 97 failures 0 depth 5 panels 9009 attempted 12247 preliminary 12909 kept 3161 upper -0x1.26a90af89729ap-13 other -0x1.26a90af89729ap-13
FLINT 3.6.0 prec 64 workers 8 group 0 stride 79 offset 0
[… 3 lines omitted …]
wall_seconds 0.799166
group 2 roots 214 visits 240 leaves 227 failures 0 depth 1 panels 52381 attempted 57646 preliminary 57886 kept 45608 upper -0x1.cbc3acd0af582p-67 other -0x1.cbc3acd0af582p-67
FLINT 3.6.0 prec 64 workers 8 group 2 stride 79 offset 0
roots 100 leaves 104 failed 0 depth 1 upper -1.89166e-11 elapsed 0.653283
roots 200 leaves 211 failed 0 depth 1 upper -6.92257e-18 elapsed 1.89409
wall_seconds 2.19848
Thu Dec 31 23:59:32 EST 2026
```

**2027-01-01T04:59:50Z** (+0:14:27) **MSG**

> The wider pilot passed its sampled ordinary boxes. At the corner, the \(v\)-derivative is close to \(-0.0255\) in one region, so the extra margin I first tried was too strong. I’ve adjusted that test to require a bound below \(-0.025146\), still stronger than the paper’s \(-0.025\), and started the full sweep. I’ll now compare the archived code against the independent derivation.

**2027-01-01T05:00:52Z** (+0:15:29) **MSG**

> The derivative sweep passed all 132 accepted boxes. I also found a problem in my first ordinary-box implementation. One fallback treated a quantity that varies across an integration segment as an uncertain constant. I’ll move that variation into the error bound and rerun the sweep before using any ordinary-box results.

**2027-01-01T05:00:52Z** (+0:15:29) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; cat .tmp/try0.out; tail -3 .tmp/try0.run; tail -3 .tmp/try1.run; python3 - [inline script, 12 lines]
[appended to file NOTES.md, 2 lines]
date
```
First lines of `NOTES.md` (2 lines):
```
00:00 EST. Full Arb implementation existed before reading certify.cpp at 23:59:50. The first derivative sweep passed 132 leaves. One pilot tried an extra v-derivative margin of 0.02734 that is too ambitious near the corn
```
→
```
Fri Jan  1 00:00:52 EST 2027
roots 4000 leaves 9266 failed 0 depth 12 upper -8.6747e-06 elapsed 49.9778
roots 4100 leaves 9446 failed 0 depth 12 upper -8.6747e-06 elapsed 50.6267
roots 4200 leaves 9695 failed 0 depth 12 upper -8.6747e-06 elapsed 52.2041
tail: cannot open '.tmp/try1.run' for reading: No such file or directory
Fri Jan  1 00:00:52 EST 2027
```

**2027-01-01T05:01:03Z** (+0:15:40) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; wc -l .tmp/try*; for p in .tmp/try*.run; do tail -4 "$p"; done; pgrep -a -u "$(id -u)" -x verify; git di …
```
→
```
Fri Jan  1 00:01:03 EST 2027
    0 .tmp/try0.out
   44 .tmp/try0.run
    1 .tmp/try3.out
    3 .tmp/try3.run
  132 .tmp/try3.tsv
  180 total
roots 4000 leaves 9266 failed 0 depth 12 upper -8.6747e-06 elapsed 49.9778
roots 4100 leaves 9446 failed 0 depth 12 upper -8.6747e-06 elapsed 50.6267
roots 4200 leaves 9695 failed 0 depth 12 upper -8.6747e-06 elapsed 52.2041
roots 4300 leaves 11262 failed 0 depth 16 upper -8.6747e-06 elapsed 66.4425
FLINT 3.6.0 prec 64 workers 8 group 3 stride 1 offset 0
roots 100 leaves 104 failed 0 depth 2 upper -0.0394775 elapsed 1.63353
wall_seconds 2.0189
3461 .tmp/verify 0 .tmp/try0.tsv
```

**2027-01-01T05:01:36Z** (+0:16:13) **CMD** (exit 0)

```
[wrote file submission/code/audit.py, 117 lines]
python3 submission/code/audit.py .tmp --prefix try --groups 3; date; for p in .tmp/try*.run; do tail -4 "$p"; done; wc -l .tmp/try*.run
```
→
```
group 3  boxes 132  deepest 2  panels 14487  volume 1/2048
  unmatched corners 0, all upper endpoints strictly negative
  modes C=132
  worst line 6, -0x1.436661ce299e2p-5, C, [1/64,1/32] [1/128,1/64] [1/64,1/32]
  worst line 5, -0x1.9d4fa5231bee7p-6, C, [0,1/64] [3/256,1/64] [1/64,1/32]
PASS
Fri Jan  1 00:01:36 EST 2027
[… 8 lines omitted …]
FLINT 3.6.0 prec 64 workers 8 group 3 stride 1 offset 0
roots 100 leaves 104 failed 0 depth 2 upper -0.0394775 elapsed 1.63353
wall_seconds 2.0189
  45 .tmp/try0.run
  23 .tmp/try1.run
   3 .tmp/try3.run
  71 total
```

**2027-01-01T05:02:57Z** (+0:17:34) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; for f in .tmp/try*.run; do tail -3 "$f"; done; wc -l .tmp/try*.run; cat .tmp/try*.out; du -sh .tmp
```
→
```
Fri Jan  1 00:02:55 EST 2027
roots 4200 leaves 9695 failed 0 depth 12 upper -8.6747e-06 elapsed 52.2041
roots 4300 leaves 11262 failed 0 depth 16 upper -8.6747e-06 elapsed 66.4425
wall_seconds 81.8462
roots 3900 leaves 6333 failed 0 depth 9 upper -1.41456e-05 elapsed 30.6461
roots 4000 leaves 7020 failed 0 depth 11 upper -1.41456e-05 elapsed 39.1107
wall_seconds 45.1543
[… 8 lines omitted …]
   87 .tmp/try2.run
    3 .tmp/try3.run
  177 total
group 0 roots 4352 visits 23428 leaves 13890 failures 0 depth 17 panels 1644163 attempted 2426978 preliminary 2760674 kept 613256 upper -0x1.23131ba72176p-17 other -0x1.23131ba72176p-17
group 1 roots 4096 visits 13226 leaves 8661 failures 0 depth 13 panels 885001 attempted 1258709 preliminary 1362918 kept 470409 upper -0x1.daa5b0b43b966p-17 other -0x1.daa5b0b43b966p-17
group 3 roots 128 visits 136 leaves 132 failures 0 depth 2 panels 14487 attempted 15010 preliminary 15010 kept 0 upper -0x1.436661ce299e2p-5 other -0x1.9d4fa5231bee7p-6
122M	.tmp
```

**2027-01-01T05:04:02Z** (+0:18:39) **MSG**

> I found a simpler way to control the small-\(a/q\) endpoint. Convexity of the logarithmic correction lets me compare each row with its limiting value without estimating a cubic approximation away from the limit. The constants appear to work through \(a/q=2^{-60}\), which would give eight overlapping dyadic bands with the computation.

**2027-01-01T05:04:02Z** (+0:18:39) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 176 lines]
date; tail -4 .tmp/try2.run; wc -l submission/writeup.tex
```
→
```
Fri Jan  1 00:04:02 EST 2027
roots 13900 leaves 14685 failed 0 depth 2 upper -3.9764e-20 elapsed 119.494
roots 14000 leaves 14787 failed 0 depth 2 upper -3.9764e-20 elapsed 120.537
roots 14100 leaves 14887 failed 0 depth 2 upper -3.9764e-20 elapsed 121.536
roots 14200 leaves 15007 failed 0 depth 2 upper -1.5296e-20 elapsed 123.638
656 submission/writeup.tex
```

**2027-01-01T05:04:42Z** (+0:19:19) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 4 lines]
.tmp/build submission/code/verify.cpp -o .tmp/verify && export OMP_NUM_THREADS=8 && for g in 3 0 1 2; do date; .tmp/verify $g .tmp/try$g.tsv > .tmp/try$g.out 2>.tmp/try$g.run; cat .tmp/try$g.out; tail -3 .tmp/try$g.run; done; date
```
→
```
Thu Dec 31 23:59:49 EST 2026
group 3 roots 128 visits 136 leaves 132 failures 0 depth 2 panels 14487 attempted 15010 preliminary 15010 kept 0 upper -0x1.436661ce299e2p-5 other -0x1.9d4fa5231bee7p-6
FLINT 3.6.0 prec 64 workers 8 group 3 stride 1 offset 0
roots 100 leaves 104 failed 0 depth 2 upper -0.0394775 elapsed 1.63353
wall_seconds 2.0189
Thu Dec 31 23:59:51 EST 2026
group 0 roots 4352 visits 23428 leaves 13890 failures 0 depth 17 panels 1644163 attempted 2426978 preliminary 2760674 kept 613256 upper -0x1.23131ba72176p-17 other -0x1.23131ba72176p-17
[… 7 lines omitted …]
wall_seconds 45.1543
Fri Jan  1 00:01:58 EST 2027
group 2 roots 16864 visits 18860 leaves 17862 failures 0 depth 2 panels 4143574 attempted 4587115 preliminary 4599804 kept 3637621 upper -0x1.7e55ae468f83ap-75 other -0x1.7e55ae468f83ap-75
roots 16700 leaves 17697 failed 0 depth 2 upper -3.95325e-23 elapsed 161.724
roots 16800 leaves 17797 failed 0 depth 2 upper -3.95325e-23 elapsed 162.88
wall_seconds 163.599
Fri Jan  1 00:04:42 EST 2027
```

**2027-01-01T05:04:52Z** (+0:19:29) **MSG**

> The limiting row simplifies because two quadratic terms cancel exactly. That gives an explicit negative contribution on \(H\le Y\le2H\). I’m writing out the perturbation bounds at fixed \(m_0,v\) so the estimate stays valid all the way to \(v=1\).

**2027-01-01T05:04:52Z** (+0:19:29) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 97 lines]
sed -i 's/F(1,2\*\*67)/F(1,2**60)/;s/through 2\^-67/through 2^-60/' submission/code/audit.py
date; tail -4 .tmp/try2.run; wc -l .tmp/try*.tsv; ls -l .tmp/try*
```
→
```
Fri Jan  1 00:04:52 EST 2027
roots 16600 leaves 17585 failed 0 depth 2 upper -3.95325e-23 elapsed 160.361
roots 16700 leaves 17697 failed 0 depth 2 upper -3.95325e-23 elapsed 161.724
roots 16800 leaves 17797 failed 0 depth 2 upper -3.95325e-23 elapsed 162.88
wall_seconds 163.599
  13890 .tmp/try0.tsv
   8661 .tmp/try1.tsv
[… 8 lines omitted …]
-rw-r--r-- 1 967391 Jan  1 00:01 .tmp/try1.tsv
-rw-r--r-- 1 189 Jan  1 00:04 .tmp/try2.out
-rw-r--r-- 1 12761 Jan  1 00:04 .tmp/try2.run
-rw-r--r-- 1 2003182 Jan  1 00:04 .tmp/try2.tsv
-rw-r--r-- 1 169 Dec 31 23:59 .tmp/try3.out
-rw-r--r-- 1 147 Dec 31 23:59 .tmp/try3.run
-rw-r--r-- 1 14241 Dec 31 23:59 .tmp/try3.tsv
```

**2027-01-01T05:05:04Z** (+0:19:41) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; python3 submission/code/audit.py .tmp --prefix try; rg -n '(2\^|e-1)' submission/code/audit.py; sed -n ' …
```
→
```
Fri Jan  1 00:04:58 EST 2027
group 0  boxes 13890  deepest 17  panels 1644163  volume 4095/4096
  unmatched corners 0, all upper endpoints strictly negative
  modes D=2057 DJ=24 DRU=111 DU=2560 F=8039 FJ=219 FT=880
  worst line 3217, -0x1.23131ba72176p-17, F, [1/16,5/64] [3/16,7/32] [7/32,1/4]
group 1  boxes 8661  deepest 13  panels 885001  volume 63/64
  unmatched corners 0, all upper endpoints strictly negative
[… 271 lines omitted …]
        }
        if(scaled)result.inflate((d.H.range()*Ball::pow2(-45)).mag());
        else result.inflate(Ball::pow2(-45).mag());
        return result;
    }
};
} // namespace w3
```

**2027-01-01T05:05:22Z** (+0:19:59) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; .tmp/venv/bin/python - [inline script, 3 lines]
ls .tmp/venv/lib/python3.12/site-packages/python_flint.libs/; sha256sum .tmp/venv/lib/python3.12/site-packages/python_flint.libs/*; file .tmp/verify; cat .tmp/flint-3.6.0/src/flint-config.h | head -90; cat .tmp/flint-3.6.0/src/arb/get_inter …
```
→
```
Fri Jan  1 00:05:22 EST 2027
pretty = True      # pretty-print repr() output
unicode = False    # use unicode characters in output
prec = 53          # real/complex precision (in bits)
dps = 15           # real/complex precision (in digits)
cap = 10           # power series precision
threads = 1        # max number of threads used internally
[… 77 lines omitted …]
1
-rw-r--r-- 1 nobody nogroup 111K Mar 16  2022 /usr/include/boost/multiprecision/gmp.hpp
<path>
<path>
?? NOTES.md
?? progress.md
?? submission/
```

**2027-01-01T05:05:29Z** (+0:20:06) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; kpsewhich article.cls; pdflatex -version | head -4; tectonic --version; du -sh <path> <path> 2>/dev/null; ls - …
```
→
```
pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023)
kpathsea version 6.3.5
Copyright 2023 Han The Thanh (pdfTeX) et al.
There is NO warranty.  Redistribution of this software is
tectonic 0.15.0Tectonic 0.15.0
52M	<path>
total 247
[… 33 lines omitted …]
Fri Jan  1 00:05:28 EST 2027
[notice] A new release of pip is available: 25.0.1 -> 26.3.1
[notice] To update, run: .tmp/venv/bin/python -m pip install --upgrade pip
   ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━ 10.1/10.1 MB 48.8 MB/s eta 0:00:00
Saved ./.tmp/python_flint-0.9.0-cp310-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl
Successfully downloaded python-flint
376b88cacd30612479e839ffdba887599d3f9c8c0e214852bf80bb2b194e4d76  .tmp/python_flint-0.9.0-cp310-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl
```

**2027-01-01T05:05:39Z** (+0:20:16) **CMD** (exit 0)

```
[wrote file .tmp/tex/test.tex, 5 lines]
tectonic --only-cached .tmp/tex/test.tex >.tmp/tex/test.log 2>&1; tail -10 .tmp/tex/test.log; date
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "test.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/test.pdf` (2.61 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
Fri Jan  1 00:05:39 EST 2027
```

**2027-01-01T05:06:33Z** (+0:21:10) **MSG**

> The analytic proof now covers \(0<a/q\le2^{-60}\). I’ve also tested the exact tiling audit on the pilot files. I’ll run the corrected verifier at 128-bit precision and keep its results separate from the pilot data.

**2027-01-01T05:07:46Z** (+0:22:23) **CMD** (exit 0)

```
[wrote file submission/code/mpfr_intervals.hpp, 147 lines]
[wrote file submission/code/build_mpfr.sh, 10 lines]
sed -i 's/\\\$/\$/g' submission/code/build_mpfr.sh
chmod +x submission/code/build_mpfr.sh
date; ls .tmp/finalA/; tail -3 .tmp/finalA/group0.log; ls -lh .tmp/w3/verify; tail -2 .tmp/w3/configure.log
```
→
```
Fri Jan  1 00:07:46 EST 2027
group0.log
group0.txt
roots 1000 leaves 4899 failed 0 depth 12 upper -8.6747e-06 elapsed 37.9637
roots 1100 leaves 5061 failed 0 depth 12 upper -8.6747e-06 elapsed 38.8736
roots 1200 leaves 5301 failed 0 depth 12 upper -8.6747e-06 elapsed 40.3353
-rwxr-xr-x 1 280K Jan  1 00:07 .tmp/w3/verify
config.status: linking src/fmpz/link/fmpz_single.c to src/fmpz/fmpz.c
config.status: executing libtool commands
```

**2027-01-01T05:08:11Z** (+0:22:48) **MSG**

> The corrected Arb sweep is running. I’ve also written a second arithmetic backend using MPFR with directed rounding at both endpoints. It will rerun the same formulas and subdivision rules, giving a separate check of the arithmetic while sharing the mathematical reduction.

**2027-01-01T05:08:12Z** (+0:22:49) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; tail -3 .tmp/finalA/group0.log; tail -3 .tmp/finalA/group1.log; wc -l .tmp/finalA/*log; nl -ba submissio …
```
→
```
Fri Jan  1 00:08:12 EST 2027
roots 4200 leaves 9434 failed 0 depth 12 upper -8.6747e-06 elapsed 57.3703
roots 4300 leaves 9540 failed 0 depth 12 upper -8.6747e-06 elapsed 57.6601
wall_seconds 57.8246
FLINT 3.6.0 prec 128 workers 8 group 1 stride 1 offset 0
roots 100 leaves 553 failed 0 depth 6 upper -1.41456e-05 elapsed 5.35975
roots 200 leaves 882 failed 0 depth 6 upper -1.41456e-05 elapsed 7.61088
[… 108 lines omitted …]
   106	inline Bound critical(const Optical<Dual>&o,Counter&stat){
   107	    const auto& c=o.d;
   108	    Dual val=-c.p*o.head()+o.smallCommon()*o.D*logL(sq(o.P*c.v),1)
   109	               +o.jensen()+o.measure(false,false,stat);
   110	    return {val.k.range().upper(),val.v.range().upper(),"C",val.k};
   111	}
   112	} // namespace w3
```

**2027-01-01T05:10:03Z** (+0:24:40) **MSG**

> The corrected 128-bit run has passed groups 0 and 1. Group 0 used 9,596 boxes, with a worst scaled upper bound around \(-8.67\times10^{-6}\). The run is now crossing the thin bands in group 2. I’m checking the infinite integration tails separately, including the derivatives at the corner.

**2027-01-01T05:10:04Z** (+0:24:41) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 230 lines]
date; for f in .tmp/finalA/*.log; do tail -1 "$f"; done
```
→
```
Fri Jan  1 00:10:04 EST 2027
wall_seconds 57.8246
wall_seconds 32.6126
roots 10400 leaves 10942 failed 0 depth 2 upper -4.92994e-16 elapsed 87.4336
```

**2027-01-01T05:10:29Z** (+0:25:06) **MSG**

> I’ve written explicit tail estimates for the preliminary integrals, the ordinary sign bounds and both corner derivatives. I’ll check the numerical allowances again with exact rational arithmetic. The thin-band sweep has passed more than 10,000 initial boxes so far.

**2027-01-01T05:10:31Z** (+0:25:08) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; ls -lh .tmp/finalA/; tail -2 .tmp/finalA/group2.log; du -sh .tmp; python3 - [inline script, 3 lines]
cat .tmp/finalA/group1.txt; wc -l submission/writeup.tex
```
→
```
Fri Jan  1 00:10:29 EST 2027
total 616K
-rw-r--r-- 1 3.3K Jan  1 00:08 group0.log
-rw-r--r-- 1 1.1M Jan  1 00:08 group0.tsv
-rw-r--r-- 1 186 Jan  1 00:08 group0.txt
-rw-r--r-- 1 3.0K Jan  1 00:08 group1.log
-rw-r--r-- 1 673K Jan  1 00:08 group1.tsv
[… 5 lines omitted …]
305M	.tmp
160 1.55356526987132e-67 7.006492321624085e-46
224 1.0938402944761943e-89 7.006492321624085e-46
160 3.292583779019342e-26 2.842170943040401e-14
224 5.7176621711487495e-55 2.842170943040401e-14
group 1 roots 4096 visits 8330 leaves 6213 failures 0 depth 6 panels 591809 attempted 813295 preliminary 815697 kept 348773 upper -0x1.daa5b0b43b98p-17 other -0x1.daa5b0b43b98p-17
983 submission/writeup.tex
```

**2027-01-01T05:11:19Z** (+0:25:56) **CMD** (exit 0)

```
[wrote file submission/code/budgets.py, 111 lines]
date; tail -3 .tmp/finalA/group2.log; ls .tmp/finalA; python3 submission/code/budgets.py
```
→
```
Fri Jan  1 00:11:19 EST 2027
roots 15200 leaves 16068 failed 0 depth 2 upper -1.53103e-21 elapsed 159.226
roots 15300 leaves 16189 failed 0 depth 2 upper -1.53103e-21 elapsed 161.897
roots 15400 leaves 16289 failed 0 depth 2 upper -1.53103e-21 elapsed 163.148
group0.log
group0.tsv
group0.txt
[… 3 lines omitted …]
group2.log
group2.txt
tail preliminary < 10^-66 < 2^-150
tail preliminary derivative < 10^-88 < 2^-150
tail ordinary < 10^-25 < 2^-45
tail derivative < 10^-54 < 2^-45
PASS 68 rational checks
```

**2027-01-01T05:11:38Z** (+0:26:15) **CMD** (exit 0)

```
[appended to file NOTES.md, 2 lines]
python3 - [inline script, 11 lines]
date; tail -3 .tmp/finalA/group2.log; du -sh .tmp; ls .tmp/finalA/
```
First lines of `NOTES.md` (2 lines):
```
00:11 EST. Proved the analytic estimate through H<=2^-60, with genuine overlap. The limiting row satisfies t1 + tj = 0 and Xj + Zh = -g. This gives a short factorization. Convexity of C^2 L2(-kappa C) in C then compares 
```
→
```
Fri Jan  1 00:11:35 EST 2027
roots 16100 leaves 17053 failed 0 depth 2 upper -1.54152e-22 elapsed 176.42
roots 16200 leaves 17153 failed 0 depth 2 upper -1.54152e-22 elapsed 177.737
roots 16300 leaves 17253 failed 0 depth 2 upper -1.54152e-22 elapsed 179.03
305M	.tmp
group0.log
group0.tsv
group0.txt
group1.log
group1.tsv
group1.txt
group2.log
group2.txt
```

**2027-01-01T05:11:42Z** (+0:26:19) **MSG**

> All 68 exact rational checks passed. They cover the Taylor-series truncations, both integration cutoffs, the endpoint constants and the old certificate’s final decimal error estimates. I’ll use the audit to check the completed run’s box union and worst bounds next.

**2027-01-01T05:11:53Z** (+0:26:30) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 27 lines]
mkdir -p submission/code/outputs
[wrote file submission/code/build.sh, 42 lines]
sed -i 's/\\\$/\$/g' submission/code/build.sh
[wrote file submission/code/run.sh, 20 lines]
sed -i 's/\\\$/\$/g' submission/code/run.sh
chmod +x submission/code/{build,run}.sh
date; bash -n submission/code/build.sh && bash submission/code/build.sh && OMP_NUM_THREADS=8 bash submission/code/run.sh .tmp/finalA; date
```
→
```
Fri Jan  1 00:06:34 EST 2027
Collecting python-flint==0.9.0 (from -r .tmp/w3/wheel.txt (line 1))
  Downloading python_flint-0.9.0-cp310-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl (10.1 MB)
     ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━ 10.1/10.1 MB 47.9 MB/s eta 0:00:00
Installing collected packages: python-flint
Successfully installed python-flint-0.9.0
.tmp/w3/flint.tar.gz: OK
[… 24 lines omitted …]
  worst line 6, -0x1.436661ce299e2p-5, C, [1/64,1/32] [1/128,1/64] [1/64,1/32]
  worst line 5, -0x1.9d4fa5231bee7p-6, C, [0,1/64] [3/256,1/64] [1/64,1/32]
charts agree at H=K=1, corner reaches 1/32 > 127/4096, analytic overlap through 2^-60
ordinary boxes 33671
accepted panels including corner 5686959
PASS
Fri Jan  1 00:11:53 EST 2027
```

**2027-01-01T05:12:04Z** (+0:26:41) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; ls -lh .tmp/finalB/ || true; cat .tmp/finalA/signs.sha256; head -2 .tmp/finalA/group0.log; grep -n 'fina …
mkdir -p submission/code/outputs; cp .tmp/finalA/{group?.tsv,group?.txt,audit.txt,signs.sha256} submission/code/outputs/; python3 submission/code/budgets.py > submission/code/outputs/budgets.txt
```
→
```
Fri Jan  1 00:12:03 EST 2027
total 1.0K
-rw-r--r-- 1 56 Jan  1 00:12 group0.log
-rw-r--r-- 1 0 Jan  1 00:11 group0.txt
96e0874ea7194e6df1e874f7d8194a40eb807ba3bbb19e53b4881d68b0b4272e  group0.tsv
90f6c9ae18efa9aa389d7f06df3a0f9e90eaf37e3c1634f4fc0314e0c4ed9c01  group1.tsv
632a5678576df5e48ff830e16eaeed426ae97cf3e5b4d5cd09d78c2eac49f688  group2.tsv
[… 7 lines omitted …]
roots 100 leaves 1366 failed 0 depth 12 upper -1.07105e-05 elapsed 15.4429
.tmp/finalA/group0.txt [-8.674700280996636e-06, -8.674700280996636e-06]
.tmp/finalA/group1.txt [-1.4145589695560524e-05, -1.4145589695560524e-05]
.tmp/finalA/group2.txt [-3.9532481223321515e-23, -3.9532481223321515e-23]
.tmp/finalA/group3.txt [-0.03947753050424631, -0.025226508394950022]
files/repair/code/certify.txt [-0.03592438982122691, -0.02505138093857068, -6.494845808998477e-07, -1.2503740543720607e-06, -4.925140334293575e-25]
[1 line(s) removed]
```

**2027-01-01T05:13:29Z** (+0:28:06) **MSG**

> The corrected Arb run passed all **33,671 ordinary boxes and 132 derivative boxes**. The independent rational audit found no gaps or overlaps in the interiors. All three worst scaled upper bounds are more negative than the archived bounds. I’ll now check the source-to-equation mapping symbolically while the MPFR cross-check runs.

**2027-01-01T05:13:30Z** (+0:28:07) **CMD** (exit 0)

```
[wrote file submission/code/algebra.py, 147 lines]
date; tail -3 .tmp/finalB/group0.log; cat .tmp/finalB/group0.txt
```
→
```
Fri Jan  1 00:13:30 EST 2027
roots 3600 leaves 8605 failed 0 depth 12 upper -8.67582e-06 elapsed 88.2755
roots 3700 leaves 8762 failed 0 depth 12 upper -8.67582e-06 elapsed 89.152
roots 3800 leaves 8887 failed 0 depth 12 upper -8.67582e-06 elapsed 89.7182
```

**2027-01-01T05:14:22Z** (+0:28:59) **CMD** (exit 0)

```
[appended to file submission/code/algebra.py, 147 lines]
date; tail -3 .tmp/finalB/group0.log; cat .tmp/finalB/group0.txt; cat .tmp/finalB/group1.txt
```
→
```
Fri Jan  1 00:14:22 EST 2027
roots 4200 leaves 9434 failed 0 depth 12 upper -8.67582e-06 elapsed 93.1153
roots 4300 leaves 9540 failed 0 depth 12 upper -8.67582e-06 elapsed 93.6072
wall_seconds 93.8712
group 0 roots 4352 visits 14840 leaves 9596 failures 0 depth 12 panels 937089 attempted 1453228 preliminary 1456942 kept 613256 upper -0x1.231cb7ad5b576p-17 other -0x1.231cb7ad5b576p-17
```

**2027-01-01T05:14:34Z** (+0:29:11) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 11 lines]
date; tail -4 .tmp/finalB/group1.log; ls .tmp/finalB; cat .tmp/finalB/group1.txt
```
→
```
Fri Jan  1 00:14:34 EST 2027
roots 3800 leaves 5898 failed 0 depth 6 upper -1.41487e-05 elapsed 51.1241
roots 3900 leaves 6008 failed 0 depth 6 upper -1.41487e-05 elapsed 51.7268
roots 4000 leaves 6114 failed 0 depth 6 upper -1.41487e-05 elapsed 52.2737
wall_seconds 52.7148
group0.log
group0.tsv
group0.txt
group1.log
group1.tsv
group1.txt
group2.log
group2.txt
group 1 roots 4096 visits 8330 leaves 6213 failures 0 depth 6 panels 591809 attempted 813295 preliminary 815697 kept 348773 upper -0x1.dac0076360703p-17 other -0x1.dac0076360703p-17
```

**2027-01-01T05:15:31Z** (+0:30:08) **MSG**

> MPFR has passed groups 0 and 1 with the same box counts as Arb. The bounds differ slightly, as expected from the different rounding methods. The symbolic comparison reads selected assignments directly from both source files, which helps catch transcription errors between the formulas and the code.

**2027-01-01T05:15:32Z** (+0:30:09) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 26 lines]
[appended to file submission/code/algebra.py, 73 lines]
python3 - [inline script, 6 lines]
date; tail -2 .tmp/finalB/group2.log; wc -l submission/code/algebra.py
```
→
```
Fri Jan  1 00:15:32 EST 2027
roots 6100 leaves 6376 failed 0 depth 2 upper -3.70812e-12 elapsed 63.6814
roots 6200 leaves 6476 failed 0 depth 2 upper -3.70812e-12 elapsed 64.8197
369 submission/code/algebra.py
```

**2027-01-01T05:15:44Z** (+0:30:21) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; grep -nE 'outside=|def rhs|return D|return -o|T[[:space:]]|A den=H|base.add|main2' submission/code/algeb …
```
→
```
Fri Jan  1 00:15:44 EST 2027
150:    """Restricted AST for scalar formulas. Numbers and decimals are exact."""
187:def rhs(code, marker):
202:    prefix='V ' if corner else 'T ' if legacy else 'A '
253:        text=rhs(code,'T u0=')
276:        'A ph=':'t*Phi1(-cellT)','A den=H+':'KY*ph',
296:    outside=code.replace('return D*X*(Cc/2-7*',').JD*X*(Cc/2-7*').replace('return D*X*(Cc/2-scale',').LD*X*(Cc/2-scale')
[… 10 lines omitted …]
349:            'T Cq=':'-(H+t)*UDs*L1(-a*t*e*v2*U1)+H*P0**2*(1-A0)*L1(A0)/t-tj*(1/2+q/6+2*H*(1-J))',
350:            'T add=':'D*X*(P*hf(v*P)-k*hf(v*k)+(hf(v)-w*hf(v*w))/2)/(t**3*e)',
351:            'main2=X/':'B**2*(-1+z/2+F*(t*e*W-H1*w))*(1-A0)*L1(A0)'
354:        if marker=='T add=':value=value.replace('hf(','oldhf(')
roots 7000 leaves 7319 failed 0 depth 2 upper -4.77354e-13 elapsed 76.8125
group 1 roots 4096 visits 8330 leaves 6213 failures 0 depth 6 panels 591809 attempted 813295 preliminary 815697 kept 348773 upper -0x1.dac0076360703p-17 other -0x1.dac0076360703p-17
1.3M	submission/code/outputs
```

**2027-01-01T05:16:02Z** (+0:30:39) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 27 lines]
date; cat .tmp/finalB/group2.log | tail -3; ls .tmp/finalB/group2.txt; cat NOTES.md | tail -6
```
→
```
Fri Jan  1 00:16:01 EST 2027
roots 7900 leaves 8282 failed 0 depth 2 upper -1.52386e-13 elapsed 92.3101
roots 8000 leaves 8386 failed 0 depth 2 upper -1.52386e-13 elapsed 93.6256
roots 8100 leaves 8486 failed 0 depth 2 upper -1.52386e-13 elapsed 94.8696
.tmp/finalB/group2.txt
23:51 EST. Pre-comparison derivation from paper inputs and printed mathematics through both trials, exact click trace, all row and outside terms and every domain recorded in first 19,984 bytes of submission/writeup.tex,  …
00:00 EST. Full Arb implementation existed before reading certify.cpp at 23:59:50. The first derivative sweep passed 132 leaves. One pilot tried an extra v-derivative margin of 0.02734 that is too ambitious near the corn …
00:11 EST. Proved the analytic estimate through H<=2^-60, with genuine overlap. The limiting row satisfies t1 + tj = 0 and Xj + Zh = -g. This gives a short factorization. Convexity of C^2 L2(-kappa C) in C then compares  …
```

**2027-01-01T05:17:25Z** (+0:32:02) **MSG**

> I noticed a counting detail in the old C++. Its integration counter increases before the sign test, so it includes some boxes later subdivided. I’ll instrument a temporary copy to distinguish work spent searching from the panels used in the accepted proof, and audit the archived tiling as well.

**2027-01-01T05:17:26Z** (+0:32:03) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 11 lines]
[wrote file submission/code/legacy.py, 109 lines]
date; tail -2 .tmp/finalB/group2.log; ls .tmp/finalB; cat .tmp/finalA/group2.txt
```
→
```
Fri Jan  1 00:17:26 EST 2027
roots 12100 leaves 12750 failed 0 depth 2 upper -1.66081e-18 elapsed 174.882
roots 12200 leaves 12850 failed 0 depth 2 upper -1.66081e-18 elapsed 176.538
group0.log
group0.tsv
group0.txt
group1.log
group1.tsv
group1.txt
group2.log
group2.txt
group 2 roots 16864 visits 18860 leaves 17862 failures 0 depth 2 panels 4143574 attempted 4587115 preliminary 4599804 kept 3637152 upper -0x1.7e55aec68f83dp-75 other -0x1.7e55aec68f83dp-75
```

**2027-01-01T05:17:46Z** (+0:32:23) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 34 lines]
[wrote file submission/code/test_audit.py, 36 lines]
date; tail -3 .tmp/finalB/group2.log; ls .tmp/finalB/; cat .tmp/finalB/group2.txt; head -2 submission/code/outputs/group3.tsv
```
→
```
Fri Jan  1 00:17:46 EST 2027
roots 12900 leaves 13607 failed 0 depth 2 upper -1.3185e-19 elapsed 193.703
roots 13000 leaves 13707 failed 0 depth 2 upper -1.3185e-19 elapsed 195.468
roots 13100 leaves 13826 failed 0 depth 2 upper -1.3185e-19 elapsed 199.037
group0.log
group0.tsv
group0.txt
group1.log
group1.tsv
group1.txt
group2.log
group2.txt
3 0 C 139 0x1p-1 0x0p+0 0x1p-5 0x0p+0 0x1p-7 0x0p+0 0x1p-6 -0x1.18e7206468079p-4 -0x1.ea9261f1cbcb7p-6
3 0 C 139 0x1p-1 0x0p+0 0x1p-5 0x0p+0 0x1p-7 0x1p-6 0x1p-5 -0x1.fb00bfd31d0a4p-5 -0x1.c9af2955fc445p-6
```

**2027-01-01T05:18:01Z** (+0:32:38) **CMD** (exit 0)

```
[appended to file progress.md, 3 lines]
python3 - [inline script, 3 lines]
[appended to file NOTES.md, 2 lines]
tail -2 .tmp/finalB/group2.log
```
First lines of `NOTES.md` (2 lines):
```
00:18 EST. Recorded 128-bit FLINT results are in submission/code/outputs. The corrected complete run used about 282.51 wall seconds with 8 workers plus the audit. The analytic estimate overlaps eight bands. MPFR 4.2.2 ba
```
→
```
Fri Jan  1 00:18:01 EST 2027
roots 13600 leaves 14348 failed 0 depth 2 upper -1.3185e-19 elapsed 209.823
roots 13700 leaves 14467 failed 0 depth 2 upper -9.78725e-20 elapsed 213.581
```

**2027-01-01T05:18:54Z** (+0:33:31) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 111 lines]
date; tail -2 .tmp/finalB/group2.log; wc -l submission/writeup.tex; cat .tmp/finalB/group2.txt
```
→
```
Fri Jan  1 00:18:54 EST 2027
roots 15600 leaves 16510 failed 0 depth 2 upper -5.37305e-22 elapsed 264.137
roots 15700 leaves 16610 failed 0 depth 2 upper -5.37305e-22 elapsed 266.089
1094 submission/writeup.tex
```

**2027-01-01T05:19:28Z** (+0:34:05) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; bash submission/code/build_mpfr.sh && ldd .tmp/w3/verify_mpfr | head -10 && OMP_NUM_THREADS=8 W3_EXE="$P …
```
→
```
Fri Jan  1 00:11:56 EST 2027
	linux-vdso.so.1 (0x00007ffcec3be000)
	libmpfr.so.6 => <path> (0x00007f4cbc86d000)
	libstdc++.so.6 => <path> (0x00007f4cbc678000)
	libm.so.6 => /lib/x86_64-linux-gnu/libm.so.6 (0x00007f4cbc584000)
	libgomp.so.1 => <path> (0x00007f4cbc543000)
	libgcc_s.so.1 => <path> (0x00007f4cbc523000)
[… 10 lines omitted …]
group 3 roots 128 visits 136 leaves 132 failures 0 depth 2 panels 14487 attempted 15010 preliminary 15010 kept 0 upper -0x1.436662d64f754p-5 other -0x1.9d4fa53637a7ep-6
wall_seconds 3.4155
  File "submission/code/audit.py", line 92
    if not legacy:\n                check_depth(g,box,int(depth))\n            l,r=map(dyadic,fields[11:13])
                   ^
SyntaxError: unexpected character after line continuation character
Fri Jan  1 00:19:28 EST 2027
```

**2027-01-01T05:19:33Z** (+0:34:10) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 90 lines]
date; tail -2 .tmp/finalB/group2.log; cat .tmp/finalB/group2.txt; tail -2 .tmp/finalB/group3.log
```
→
```
Fri Jan  1 00:19:33 EST 2027
roots 16800 leaves 17797 failed 0 depth 2 upper -3.95328e-23 elapsed 297.89
wall_seconds 299.185
group 2 roots 16864 visits 18860 leaves 17862 failures 0 depth 2 panels 4143574 attempted 4587115 preliminary 4599804 kept 3637152 upper -0x1.7e565f017219fp-75 other -0x1.7e565f017219fp-75
roots 100 leaves 104 failed 0 depth 2 upper -0.0394775 elapsed 2.78012
wall_seconds 3.4155
```

**2027-01-01T05:19:38Z** (+0:34:15) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; ./files/python submission/code/algebra.py --legacy files/repair/code/certify.cpp; python3 submission/cod …
```
→
```
Fri Jan  1 00:19:37 EST 2027
Traceback (most recent call last):
  File "submission/code/algebra.py", line 372, in <module>
    main()
  File "submission/code/algebra.py", line 365, in main
    mathematics()
  File "submission/code/algebra.py", line 94, in mathematics
[… 8 lines omitted …]
    if not legacy:\n                check_depth(g,box,int(depth))\n            l,r=map(dyadic,fields[11:13])
                   ^
SyntaxError: unexpected character after line continuation character
group 3 roots 128 visits 136 leaves 132 failures 0 depth 2 panels 14487 attempted 15010 preliminary 15010 kept 0 upper -0x1.436662d64f754p-5 other -0x1.9d4fa53637a7ep-6
?? NOTES.md
?? progress.md
?? submission/
```

**2027-01-01T05:19:45Z** (+0:34:22) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; sed -i '92s/\\n/\n/g' submission/code/audit.py; sed -i 's/2\*T\*(a\*v\*g+h\*R0/2*T*(a*v*h*ep+h*R0/' submission …
python3 submission/code/test_audit.py; ./files/python submission/code/algebra.py --legacy files/repair/code/certify.cpp; rg -n '\\\\n' submission/code/*.py
```
→
```
REJECTED delete one
REJECTED duplicate one
REJECTED equal-volume gap and excess
REJECTED first partial zero
REJECTED second partial positive
REJECTED wrong depth
PASS
[… 13 lines omitted …]
  File "submission/code/algebra.py", line 277, in current
    check(code,'W3 geometry',{
  File "submission/code/algebra.py", line 276, in check
    except Exception as err:raise ArithmeticError((marker,formula)) from err
                            ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
ArithmeticError: ('\\n                A den=', '(s+root(wm))**2')
submission/code/algebra.py:287:        '\\n                A den=':'(s+root(wm))**2',
```

**2027-01-01T05:19:56Z** (+0:34:33) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; sed -i "287s/'\\\\\\\\n                A den='/(\\x27A den=\\x27,\\x27sq(c.s\\x27)/" submission/code/algebra.p …
sed -n '287p' submission/code/algebra.py; ./files/python submission/code/algebra.py --legacy files/repair/code/certify.cpp; python3 submission/code/audit.py .tmp/finalB > .tmp/finalB/audit.txt && tail -5 .tmp/finalB/audit.txt; date
```
→
```
        ('A den=','sq(c.s'):'(s+root(wm))**2',
Traceback (most recent call last):
  File "submission/code/algebra.py", line 275, in check
    try:same(tag,parse(rhs(text,marker),env),parse(formula,env))
                       ^^^^^^^^^^^^^^^^
  File "submission/code/algebra.py", line 194, in rhs
    raise ValueError((token,code.count(token)))
[… 12 lines omitted …]
ArithmeticError: ('Ep=', 'Gt/(1+a*v*te*rp)')
  worst line 5, -0x1.9d4fa53637a7ep-6, C, [0,1/64] [3/256,1/64] [1/64,1/32]
charts agree at H=K=1, corner reaches 1/32 > 127/4096, analytic overlap through 2^-60
ordinary boxes 33671
accepted panels including corner 5686959
PASS
Fri Jan  1 00:19:56 EST 2027
```

**2027-01-01T05:19:59Z** (+0:34:36) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; wc -l .tmp/finalB/audit.txt; cat .tmp/finalB/audit.txt | head -6; python3 submission/code/audit.py > .tm …
```
→
```
Fri Jan  1 00:19:53 EST 2027
0 .tmp/finalB/audit.txt
Fri Jan  1 00:19:59 EST 2027
```

**2027-01-01T05:20:02Z** (+0:34:39) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; sed -i "s/'Ep=':'Gt\//' Ep=':'Gt\//" submission/code/algebra.py; ./files/python submission/code/algebra.py --l …
```
→
```
Traceback (most recent call last):
  File "submission/code/algebra.py", line 275, in check
    try:same(tag,parse(rhs(text,marker),env),parse(formula,env))
                       ^^^^^^^^^^^^^^^^
  File "submission/code/algebra.py", line 194, in rhs
    raise ValueError((token,code.count(token)))
ValueError: (' Ep=', 0)
[… 7 lines omitted …]
    check(code,'W3 geometry',{
  File "submission/code/algebra.py", line 276, in check
    except Exception as err:raise ArithmeticError((marker,formula)) from err
                            ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
ArithmeticError: (' Ep=', 'Gt/(1+a*v*te*rp)')
Fri Jan  1 00:20:02 EST 2027
21 .tmp/newaudit
```

**2027-01-01T05:20:07Z** (+0:34:44) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; sed -i "s/' Ep=':'Gt\//'\;Ep=':'Gt\//" submission/code/algebra.py; ./files/python submission/code/algebra.py - …
```
→
```
Traceback (most recent call last):
  File "submission/code/algebra.py", line 275, in check
    try:same(tag,parse(rhs(text,marker),env),parse(formula,env))
                 ^^^^^^^^^^^^^^^^^^^^^^^^^^^
  File "submission/code/algebra.py", line 185, in parse
    return translate(ast.parse(text,mode="eval").body,env or {})
           ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
[… 44 lines omitted …]
                            ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
ArithmeticError: (('return ', 'X*sq(ib)'), 'X*ib**2*(-1+z/2+F*(t*e*W-H1*w))')
Fri Jan  1 00:20:07 EST 2027
group 0  boxes 9596  deepest 12  panels 937089  volume 4095/4096
  unmatched corners 0, all upper endpoints strictly negative
  modes D=527 DJ=24 DRU=73 DU=10 F=7855 FJ=219 FR=8 FT=880
ea2bd8c33980e7bce96083467ffb1bbb0bcdda460a9d1fe3e05cd0367d214b2b  submission/code/outputs/audit.txt
```

**2027-01-01T05:20:14Z** (+0:34:51) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; sed -i "/        a=args\[0\]/i\        if f=='H1' and not args:return s.Symbol(f)" submission/code/algebra.py
./files/python submission/code/algebra.py --legacy files/repair/code/certify.cpp 2>&1 | tail -15; date; (cd .tmp/finalB && sha256sum group?.tsv group?.txt audit.txt > signs.sha256); mkdir -p submission/code/outputs/mpfr; cp .tmp/finalB/{gro …
```
→
```
atoms  3
row  12
logs  6
scaled  1
corner  2
reference  6
W3 row  20
[… 2 lines omitted …]
W3 bounds  8
old ordinary  12
old corner  6
old geometry  32
old outside  12
PASS 200 identities or local assignments
Fri Jan  1 00:20:13 EST 2027
```

**2027-01-01T05:20:26Z** (+0:35:03) **MSG**

> The 160-bit MPFR run passed the same 33,671 ordinary boxes and 132 corner boxes. Both tilings passed the strengthened audit, including depth checks. The audit also rejected six deliberately damaged files, including one where a gap and a duplicate had exactly the same volume. The symbolic checks passed 200 identities and selected assignments across the two implementations.

**2027-01-01T05:20:51Z** (+0:35:28) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 69 lines]
date; wc -l .tmp/w3/legacy/archive-leaves.txt; head -2 .tmp/w3/legacy/archive-leaves.txt; tail -2 .tmp/legacy-report.txt
```
→
```
Fri Jan  1 00:20:51 EST 2027
20693 .tmp/w3/legacy/archive-leaves.txt
3 0 C 354 0x1.4p+5 0x1.8p-5 0x1p-4 0x0p+0 0x1p-8 0x0p+0 0x1p-6 -0x1.883a6a817be1bp-4 -0x1.1fb4e941591a3p-5 0 0 0 0 0
3 0 C 354 0x1.4p+5 0x1p-6 0x1p-5 0x0p+0 0x1p-8 0x0p+0 0x1p-6 -0x1.70d6454b641d9p-4 -0x1.0de177dfb5a08p-5 0 0 0 0 0
```

**2027-01-01T05:20:56Z** (+0:35:33) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; tail -28 files/paper/main.tex; grep -n "onecolumn\|twocolumn\|widetext" files/paper/{main,app_cert}.tex; …
```
→
```
Fri Jan  1 00:20:56 EST 2027
% TODO(authors): Add funding and computing resources.
% TODO(authors): Add author contributions and competing interests.
\end{acknowledgments}
\section*{Data availability}
The polynomial and interval verifiers, symbolic checks, finite Lean proofs, and numerical data for Fig.~\ref{fig:phase} accompany the manuscript.
% TODO(authors): Add the data DOI.
[… 24 lines omitted …]
instrumented
instrumented.cpp
$T=\ell Y$ for the original law. This permits choosing the finite
list before tightening other tolerances and before taking $m$ to
infinity. This compactness consequence is existential at fixed
parameters. It makes no assertion of an effective size switch for
the full sampling theorem.
```

**2027-01-01T05:21:47Z** (+0:36:24) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 149 lines]
date; wc -l .tmp/w3/legacy/archive-leaves.txt; head -4 .tmp/legacy-report.txt; wc -c submission/writeup.tex
```
→
```
Fri Jan  1 00:21:47 EST 2027
85189 .tmp/w3/legacy/archive-leaves.txt
61694 submission/writeup.tex
```

**2027-01-01T05:22:07Z** (+0:36:44) **MSG**

> I’ve added a separate check of W8a, the local result near the transition. It keeps C5 and W7 as explicit hypotheses and doesn’t use the global interval sweep. I’ll verify its expansion coefficients symbolically and test the replacement both as a standalone PDF and inside a temporary copy of the manuscript.

**2027-01-01T05:22:07Z** (+0:36:44) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 15 lines]
date; wc -l .tmp/w3/legacy/archive-leaves.txt; head -4 .tmp/legacy-report.txt; tail -3 submission/writeup.tex; ls .tmp/w3/legacy
```
→
```
Fri Jan  1 00:22:07 EST 2027
89282 .tmp/w3/legacy/archive-leaves.txt
interval sweeps.\eop
\fi
\WThreeEnd
archive-leaves.txt
instrumented
instrumented.cpp
```

**2027-01-01T05:24:43Z** (+0:39:20) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; wc -l .tmp/w3/legacy/archive-leaves.txt; cat submission/code/run.sh; mkdir -p .tmp/tex; tectonic --only-cached …
```
→
```
124119 .tmp/w3/legacy/archive-leaves.txt
#!/usr/bin/env bash
# Run from the workspace root. This does not modify archived results.
set -eu -o pipefail
src=$(cd "$(dirname "$0")" && pwd)
work="$PWD/.tmp/w3"
dest=${1:-"$work/check"}
[… 50 lines omitted …]
Custom Metadata: no
Metadata Stream: no
Tagged:          no
UserProperties:  no
Suspects:        no
Form:            none
JavaScript:      no
```

**2027-01-01T05:24:50Z** (+0:39:27) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; dest=$(python3 submission/code/preview_paper.py); echo "$dest" > .tmp/preview-path; (cd "$dest" && tectonic -- …
```
→
```
warning: main.tex:50: Underfull \hbox (badness 1874) in paragraph at lines 50--50
warning: w3cert:1069: Underfull \hbox (badness 4954) in paragraph at lines 1068--1069
warning: w3cert:1090: Underfull \hbox (badness 1365) in paragraph at lines 1089--1090
warning: app_status:36: Underfull \hbox (badness 1158) in paragraph at lines 35--36
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
warning: app_status:46: Underfull \hbox (badness 5260) in paragraph at lines 46--46
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `main.pdf` (839.88 KiB)
note: Writing `main.blg` (934 B)
note: Writing `main.log` (20.48 KiB)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
```

**2027-01-01T05:25:02Z** (+0:39:39) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; set -e; ./files/python submission/code/algebra.py | tee submission/code/outputs/algebra.txt; ./files/python su …
```
→
```
entropy  2
scalar  5
roots  8
atoms  3
row  12
logs  6
scaled  1
[… 33 lines omitted …]
  unmatched corners 0, all upper endpoints strictly negative
  modes C=512
  worst line 4, -0x1.264ae7ed264bep-5, C, [0,1/64] [3/256,1/64] [1/64,1/32]
  worst line 4, -0x1.9a711b76737d1p-6, C, [0,1/64] [3/256,1/64] [1/64,1/32]
accepted ordinary panels 38655498
PASS archived coverage and thresholds
Fri Jan  1 00:25:02 EST 2027
```

**2027-01-01T05:25:15Z** (+0:39:52) **MSG**

> The archived C++ replay matched every reported bound and count. I also checked its accepted boxes for gaps and overlaps. The replacement builds inside a temporary copy of the paper, and I’ve started single-worker reruns to check whether parallel scheduling affects either new certificate.

**2027-01-01T05:25:15Z** (+0:39:52) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; cp .tmp/legacy-report.txt submission/code/outputs/legacy.txt
sed -n '86,215p' submission/writeup.tex; ls -l .tmp/serialA*; cat .tmp/tex/writeup.log | sed -n '342,368p'; rg 'G\(\\Delta|eq:spin|WThreePaper|label' submission/writeup.tex | head -75
```
→
```
$N_{\rm col}=a_1^\dagger a_1+a_2^\dagger a_2$,
$H_\varphi=(\exp(i\varphi)a_1^\dagger a_2+
\exp(-i\varphi)a_2^\dagger a_1)/2$ and
\[
 G=\max_\varphi \E\log\tr\left(\varpi^{\otimes2}
            \exp(\Delta N_{\rm col}+\sigma H_\varphi)\right).
\]
[… 185 lines omitted …]
\subsection{From bound to source}\label{sec:w8-map}
\caption{\label{tab:w8-outside}The two optical bounds. A change of
\caption{\label{tab:w8-row}Translation of the measurement and the
\subsection{Certification and tiling audit}\label{w3:outcome}
\ifdefined\WThreePaper\else
\section{Local comparison without the global sweep}\label{w3:local}
\noindent\textbf{Companion check of W8a.}\label{lem:W8a}
```

**2027-01-01T05:25:28Z** (+0:40:05) **PATCH** apply_patch: submission/writeup.tex (update, +10/-9 lines)

**2027-01-01T05:25:59Z** (+0:40:36) **CMD** (exit 0)

```
[wrote file submission/code/approach.py, 81 lines]
./files/python submission/code/approach.py | tee submission/code/outputs/approach.txt; date; ls -l .tmp/serialA
```
→
```
OK z to O(ell^3) = -ell*(2*ell*u + 2*ell - u)/u**2
OK denominator constant = 0
OK numerator constant = 0
OK denominator linear = u*(u + 1)*(u + 3)
OK alpha constant = 2/(u + 3)
OK alpha linear = -(2*u**3 + 4*u**2 + 5*u + 2)/(u**2*(u + 3)**2)
OK C+ constant = u*(u + 2)
[… 8 lines omitted …]
OK critical cost quadratic = 0
OK critical cost quartic = -(2*u**2 + 4*u + 1)/(2*u**2*(u + 1)**3*(u + 2)**4)
PASS 17 approach and critical coefficients
Fri Jan  1 00:25:59 EST 2027
total 1
-rw-r--r-- 1 57 Jan  1 00:25 group0.log
-rw-r--r-- 1 0 Jan  1 00:25 group0.txt
```

**2027-01-01T05:26:43Z** (+0:41:20) **MSG**

> All 17 symbolic checks of the W8a expansion passed, including the vanishing quadratic term and the negative quartic coefficient at criticality. I’m now checking the hand estimates and the code side by side, especially where an interval branch drops a nonpositive term or uses a limiting value.

**2027-01-01T05:26:43Z** (+0:41:20) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; cat submission/code/mpfr_intervals.hpp; cat submission/code/audit.py; ls -l submission/code/outputs; cat .tmp/ …
```
→
```
// Optional second arithmetic backend. The primary proof uses FLINT Arb.
// This cross-check uses MPFR endpoints and MPFR upper remainders only.
#pragma once
#include <mpfr.h>
#include <array>
#include <stdexcept>
#include <cmath>
[… 293 lines omitted …]
-rw-r--r-- 1 2212 Jan  1 00:25 legacy.txt
drwxr-xr-x 2 12 Jan  1 00:20 mpfr
-rw-r--r-- 1 692 Jan  1 00:12 signs.sha256
-rw-r--r-- 1 167 Jan  1 00:20 test_audit.txt
FLINT 3.6.0 prec 128 workers 1 group 0 stride 1 offset 0
roots 100 leaves 1830 failed 0 depth 12 upper -1.07105e-05 elapsed 83.477
Fri Jan  1 00:26:43 EST 2027
```

**2027-01-01T05:28:28Z** (+0:43:05) **CMD** (exit 0)

```
[wrote file submission/code/replay.cpp, 95 lines]
[wrote file submission/code/replay.sh, 11 lines]
chmod +x submission/code/replay.sh
date; tail -2 .tmp/serialA/group0.log
```
→
```
Fri Jan  1 00:28:28 EST 2027
roots 800 leaves 4479 failed 0 depth 12 upper -8.6747e-06 elapsed 181.699
roots 900 leaves 4719 failed 0 depth 12 upper -8.6747e-06 elapsed 190.16
```

**2027-01-01T05:28:51Z** (+0:43:28) **MSG**

> I’ve added a way to recheck any recorded box directly from its six endpoints and integration settings. I’m also replaying every box with undefined-behavior checks enabled.

**2027-01-01T05:28:52Z** (+0:43:29) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; ldd .tmp/w3/verify; ldd .tmp/w3/verify_mpfr; getconf GNU_LIBC_VERSION; g++ --version | head -1; python3  …
```
→
```
Fri Jan  1 00:28:52 EST 2027
	linux-vdso.so.1 (0x00007ffd71df4000)
	libflint-6839011d.so.24.0.0 => .tmp/w3/env/lib/python3.12/site-packages/python_flint.libs/libflint-6839011d.so.24.0.0 (0x00007f5ffe98f000)
	libstdc++.so.6 => /lib/x86_64-linux-gnu/libstdc++.so.6 (0x00007f5ffe756000)
	libm.so.6 => /lib/x86_64-linux-gnu/libm.so.6 (0x00007f5ffe66f000)
	libgomp.so.1 => /lib/x86_64-linux-gnu/libgomp.so.1 (0x00007f5ffe625000)
	libgcc_s.so.1 => /lib/x86_64-linux-gnu/libgcc_s.so.1 (0x00007f5ffe605000)
[… 71 lines omitted …]
124:\subsection{A sign certificate}\label{app:certC}
125:\begin{plemma}{C5}{computer-assisted global rate comparison}\label{lem:C5}
127:\begin{equation}
130: \label{eq:rateineq}
170:\begin{plemma}{C6}{second moments, computer-assisted}\label{lem:C6}
181:\begin{equation}
184: \label{eq:crit}
```

**2027-01-01T05:29:09Z** (+0:43:46) **CMD** (exit 0)

```
[wrote file submission/code/environment.py, 44 lines]
python3 submission/code/environment.py | tee submission/code/outputs/environment.txt; date
```
→
```
Ubuntu 22.04.5 LTS x86_64 glibc 2.35
AMD EPYC 7302 16-Core Processor
g++ (Ubuntu 11.4.0-1ubuntu1~22.04.3) 11.4.0
tiling Python 3.10.19
algebra Python 3.12.16 SymPy 1.14.0
wheel python-flint 0.9.0
tectonic 0.15.0Tectonic 0.15.0
[… 12 lines omitted …]
   libstdc++.so.6.0.34 d3f1293e2d2161711b793ab445cfcf579e6fd45e6dd03ae2b70ddf6be2f9c3c7
   libgomp.so.1.0.0 9695a4d9ff838726ec403c5eab52840cc5737da18905f72f5ce094cc805eb036
   libgmp.so.10.5.0 42d12c2b0a0178e4e452a1d21fc130d8dc521ec0c364c1025357e8e8902f2f8c
  GMP 6.3.0
  GMP bits per limb 64
  MPFR 4.2.2 TLS 1
Fri Jan  1 00:29:09 EST 2027
```

**2027-01-01T05:30:41Z** (+0:45:18) **CMD** (exit 0)

```
[wrote file submission/expression_map.md, 40 lines]
date; tail -3 .tmp/replay_ubsan_A.txt; tail -2 .tmp/serialA/group0.log
```
→
```
Fri Jan  1 00:30:41 EST 2027
FLINT 3.6.0 group 1
PASS 6213 bounds, 591809 panels
FLINT 3.6.0 group 2
roots 4000 leaves 9177 failed 0 depth 12 upper -8.6747e-06 elapsed 321.919
roots 4100 leaves 9284 failed 0 depth 12 upper -8.6747e-06 elapsed 324.496
```

**2027-01-01T05:30:50Z** (+0:45:27) **MSG**

> The expression map now traces each physical input and branch to the manuscript, the archived C++, and the new verifier. I found two reporting details worth clarifying. The old closed boxes include the shared corner edges, and the reported 42,302,941 integration intervals include completed evaluations that later triggered subdivision. Neither changes the sign proof.

**2027-01-01T05:31:07Z** (+0:45:44) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; sed -i 's/`app_weight.tex` 56–70/`app_weight.tex` 54–70/g' submission/expression_map.md
sed -i "s/print(read('tectonic','--version'))/print('Tectonic',read('tectonic','--version').split()[-1])/" submission/code/environment.py
python3 submission/code/environment.py > submission/code/outputs/environment.txt
[wrote file submission/code/timings.py, 30 lines]
python3 submission/code/timings.py .tmp/finalA .tmp/finalB|tee submission/code/outputs/timings.txt
date; rg 'uses|\.tex|\.md' files/repair/lean/README* | head -3
```
→
```
FLINT 3.6.0 prec 128 workers 8
  group 0 seconds 57.8246
  group 1 seconds 32.6126
  group 2 seconds 189.698
  group 3 seconds 2.37143
  total wall seconds for the four sweeps 282.50663
MPFR 4.2.2 prec 160 workers 8
  group 0 seconds 93.8712
  group 1 seconds 52.7148
  group 2 seconds 299.185
  group 3 seconds 3.4155
  total wall seconds for the four sweeps 449.1865
Fri Jan  1 00:31:07 EST 2027
**Proved in Lean 4.35.0 with Mathlib.** `Finite.lean` proves `Threshold.fiber` (S3's finite normalization inequality using an arbitrary probability vector that rescales to the estimated mass, including the zero case), `T …
Use a fresh destination for the template. The checked run printed `check.txt`, with only the usual `propext`, `Classical.choice` and `Quot.sound` axioms. The build uses the shared dependency cache. No admitted lemmas or  …
```

**2027-01-01T05:32:10Z** (+0:46:47) **CMD** (exit 0)

```
[wrote file submission/code/README.md, 107 lines]
tail -4 .tmp/replay_ubsan_A.txt; date; cat submission/code/outputs/test_audit.txt; cat .tmp/serialA/group1.log | tail -2
```
First lines of `submission/code/README.md` (107 lines):
```
# Reproducing the W8 sign check
Run commands from the workspace root with Bash. The new proofs use `code/` and `writeup.tex` only. The two optional archive comparisons and the paper preview need the original local inputs. Results in `outputs/` are read
## Quick checks on the supplied data
'''bash
set -euo pipefail
S="$PWD/submission/code"
W="$PWD/.tmp/w3"
A="$S/outputs"
B="$A/mpfr"
mkdir -p "$W"
export TMPDIR="$W" OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
```
→
```
PASS 9596 bounds, 937089 panels
FLINT 3.6.0 group 1
PASS 6213 bounds, 591809 panels
FLINT 3.6.0 group 2
Fri Jan  1 00:32:10 EST 2027
REJECTED delete one
REJECTED duplicate one
REJECTED equal-volume gap and excess
REJECTED first partial zero
REJECTED second partial positive
REJECTED wrong depth
PASS
roots 100 leaves 566 failed 0 depth 6 upper -1.41456e-05 elapsed 42.0747
roots 200 leaves 905 failed 0 depth 6 upper -1.41456e-05 elapsed 60.5666
```

**2027-01-01T05:32:58Z** (+0:47:35) **MSG**

> The reproduction guide now includes the package hashes, compiler flags, rounding assumptions, and commands for both full sweeps. The instrumented Arb replay has passed groups 0 and 1. I’ll use the saved outputs to check the manuscript edits and the exact wording of the verdicts.

**2027-01-01T05:32:58Z** (+0:47:35) **CMD** (exit 0)

```
[wrote file submission/verdicts.md, 32 lines]
cat .tmp/serialA/group1.log | tail -1; tail -1 .tmp/replay_ubsan_A.txt; date
```
→
```
roots 600 leaves 1970 failed 0 depth 6 upper -1.41456e-05 elapsed 122.803
FLINT 3.6.0 group 2
Fri Jan  1 00:32:58 EST 2027
```

**2027-01-01T05:33:36Z** (+0:48:13) **CMD** (exit 0)

```
[wrote file submission/paper_changes.md, 66 lines]
date; tail -2 .tmp/replay_ubsan_A.txt; tail -1 .tmp/serialA/group1.log
```
→
```
Fri Jan  1 00:33:36 EST 2027
PASS 6213 bounds, 591809 panels
FLINT 3.6.0 group 2
roots 1500 leaves 3444 failed 0 depth 6 upper -1.41456e-05 elapsed 166.896
```

**2027-01-01T05:33:46Z** (+0:48:23) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 7 lines]
find submission -type f -name "*.pyc" -ls|head; nl -ba files/paper/main.tex|sed -n '70,74p;96,100p'|cut -b1-116; tail -3 .tmp/replay_ubsan_A.txt; date; head -5 .tmp/serialA.log
```
→
```
audit
[-8.674700280996636e-06, -1.4145589695560524e-05, -3.9532481223321515e-23, -0.03947753050424631, -0.025226508394950022]
mpfr/audit
[-8.675818970539243e-06, -1.4148655913318308e-05, -3.953275926526762e-23, -0.039477532426174605, -0.025226508464465607]
legacy
[-6.494845808998477e-07, -1.2503740543720607e-06, -4.925140334293575e-25, -0.03592438982122691, -0.02505138093857068]
wheel python-flint 0.9.0
[… 9 lines omitted …]
   100	 \begin{aligned}
FLINT 3.6.0 group 1
PASS 6213 bounds, 591809 panels
FLINT 3.6.0 group 2
Fri Jan  1 00:33:46 EST 2027
group 0 roots 4352 visits 14840 leaves 9596 failures 0 depth 12 panels 937089 attempted 1453228 preliminary 1456942 kept 613256 upper -0x1.23131ba721829p-17 other -0x1.23131ba721829p-17
wall_seconds 332.704
```

**2027-01-01T05:34:08Z** (+0:48:45) **MSG**

> The verdict table and six proposed manuscript edits are drafted. W8 needs no change to its statement. The edits update the proof, arithmetic description, counts, and notation, while leaving the sampling theorem and its existing qualifications intact.

**2027-01-01T05:34:09Z** (+0:48:46) **CMD** (exit 0)

```
[wrote file submission/code/compare.py, 66 lines]
python3 submission/code/compare.py | tee submission/code/outputs/compare.txt
date; tail -1 .tmp/replay_ubsan_A.txt; tail -1 .tmp/serialA/group1.log
```
→
```
Arb
  0: 9596 leaves, depth 12, 937089 panels
  1: 6213 leaves, depth 6, 591809 panels
  2: 17862 leaves, depth 2, 4143574 panels
  3: 132 leaves, depth 2, 14487 panels
MPFR
  0: 9596 leaves, depth 12, 937089 panels
[… 6 lines omitted …]
2    -4.9251403E-25 -3.9532481E-23 -3.9532759E-23
dK    -3.5924389E-2 -3.9477530E-2 -3.9477532E-2
dv    -2.5051380E-2 -2.5226508E-2 -2.5226508E-2
PASS same grids, modes and panel counts, comparison of strict upper bounds
Fri Jan  1 00:34:09 EST 2027
FLINT 3.6.0 group 2
roots 3400 leaves 5447 failed 0 depth 6 upper -1.41456e-05 elapsed 201.541
```

**2027-01-01T05:35:34Z** (+0:50:11) **MSG**

> Separately, the instrumented Arb replay verified all 33,803 recorded boxes against their stored bounds. The MPFR replay is underway.

**2027-01-01T05:35:36Z** (+0:50:13) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 15 lines]
[appended to file NOTES.md, 2 lines]
[appended to file progress.md, 4 lines]
sed -i '/^python3 "\$S\/budgets.py" |/a python3 "$S/compare.py" | diff -u "$A/compare.txt" -' submission/code/README.md
sed -i 's/`budgets.py` checks/`compare.py` recomputes maxima, counts and comparisons between the three runs, with outward rounding for the displayed decimals. `budgets.py` checks/' submission/code/README.md
date; tectonic --only-cached --keep-logs --outdir .tmp/tex submission/writeup.tex >.tmp/tex/build.log 2>&1; grep -E 'Overfull|undefined|multiply defined' .tmp/tex/writeup.log || true; pdfinfo .tmp/tex/writeup.pdf|rg 'Pages|Page size'; pdfto …
```
First lines of `NOTES.md` (2 lines):
```
00:35 EST. The primary sweep and MPFR cross-check have both passed. Also passed exact tiling, depth and six negative tests. The precomparison trajectory is recorded above. The archived replay was instrumented only in .tm
```
→
```
Fri Jan  1 00:35:34 EST 2027
Pages:           19
Page size:       612 x 792 pts (letter)
  worst line 5, -0x1.9d4fa53637a7ep-6, C, [0,1/64] [3/256,1/64] [1/64,1/32]
charts agree at H=K=1, corner reaches 1/32 > 127/4096, analytic overlap through 2^-60
ordinary boxes 33671
accepted panels including corner 5686959
PASS
MPFR 4.2.2 group 0
Fri Jan  1 00:35:36 EST 2027
```

**2027-01-01T05:35:52Z** (+0:50:29) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; head -20 .tmp/tex/writeup.txt; python3 - [inline script, 5 lines]
head -12 files/paper/app_cert.tex; grep -n -e 'not ' -e ';' submission/writeup.tex | head -20; date
```
→
```
                Global spin comparison at positive information
                      An independent certificate for W8
                                          Proof hardening W3
1     Certificate for W8
1.1   Hypotheses and target
Throughout, the physical scalars are fixed at their limiting values. There is no limit in the size of
a circuit in this proof. All numerical constants and finite tests below are effective and universal.
[… 47 lines omitted …]
1113: If the denominator enclosure does not give a lower bound above
1119: Use mode R if this or the squared root sum cannot be bounded
1145: \item If the first sign test does not already give a negative
1166:an incomplete run is not a certificate.
1202:Corner & 132 & 2 & 14487 & $-.03947,\;-.02522$\\
1235:expressions and derivatives. They are not uniform negative
Fri Jan  1 00:35:52 EST 2027
```

**2027-01-01T05:35:57Z** (+0:50:34) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; sed -n '30,157p' submission/code/algebra.py; sed -n '247,265p' submission/writeup.tex; tail -1 .tmp/serialA/gr …
```
→
```
    def bf(weight,log):
        return (1+y)*l0-y-((1+weight*y)*log-weight*y)/weight
    f=bf(P,l1)-bf(w,l2)/2-(1+y)*((l0+l2)/2-l1)
    same("entropy",x*f.subs({P:x/(1+x), w:x/(alpha+x)}), -l1+alpha*l2/2)
    same("entropy",(P-w/2-s.Rational(1,2)), -(1-P)+(1-w)/2)
    # w3:scalars
    make={a:H*chi,q:K*chi,t:1-H*chi,e:1-K*chi,M:chi+(1-H*chi)*M2}
[… 134 lines omitted …]
 g_-=-avG_m/(1-Pv),\quad E_p=G_t/H_+,\notag\\
 H_+&=h(1+Pv)=1+atev(R+vc_+),\qquad
 l(1-Pv)=1-atev(R-vc_-).
 \label{w3:roots}
roots 2300 leaves 2426 failed 0 depth 2 upper -1.05611e-07 elapsed 94.7684
MPFR 4.2.2 group 0
Fri Jan  1 00:35:57 EST 2027
```

**2027-01-01T05:36:47Z** (+0:51:24) **PATCH** apply_patch: submission/writeup.tex (update, +48/-13 lines)

**2027-01-01T05:37:05Z** (+0:51:42) **MSG**

> I expanded the optical derivation to show how the two-color matrix acts on each number sector and why the same phase maximizes every site trace. The write-up now also states the precise change of variables between F1 and W8, so a reader can start from the two scalar equations alone.

**2027-01-01T05:37:53Z** (+0:52:30) **MSG**

> I found a shorter way to bound the logarithmic loss at the analytic endpoint. It compares directly to the quadratic reference and removes one perturbation estimate. I’ll check that argument in Lean, along with the signed-vertex identity used by the tiling audit.

**2027-01-01T05:38:37Z** (+0:53:14) **CMD** (exit 0)

```
[wrote file .tmp/lean/Loss.lean, 45 lines]
wc -c .tmp/lean/probe.out; date
```
→
```
4646 .tmp/lean/probe.out
Fri Jan  1 00:38:37 EST 2027
```

**2027-01-01T05:38:47Z** (+0:53:24) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; set -e
source <path>
cp -R "$LEAN_ENV/template" .tmp/lean
export LEAN_NUM_THREADS=1
cd .tmp/lean
[wrote file Probe.lean, 30 lines]
lean --version; lake env lean -j1 Probe.lean >probe.out 2>&1 || true; cat probe.out; date
```
→
```
Lean (version 4.35.0, x86_64-unknown-linux-gnu, commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)
Real.log_le_sub_one_of_pos {x : ℝ} (hx : 0 < x) : Real.log x ≤ x - 1
Real.log_div {x y : ℝ} (hx : x ≠ 0) (hy : y ≠ 0) : Real.log (x / y) = Real.log x - Real.log y
monotoneOn_of_deriv_nonneg {D : Set ℝ} (hD : Convex ℝ D) {f : ℝ → ℝ} (hf : ContinuousOn f D)
  (hf' : DifferentiableOn ℝ f (interior D)) (hf'_nonneg : ∀ x ∈ interior D, 0 ≤ deriv f x) : MonotoneOn f D
monotoneOn_of_hasDerivWithinAt_nonneg {D : Set ℝ} (hD : Convex ℝ D) {f f' : ℝ → ℝ} (hf : ContinuousOn f D)
  (hf' : ∀ x ∈ interior D, HasDerivWithinAt f (f' x) (interior D) x) (hf'₀ : ∀ x ∈ interior D, 0 ≤ f' x) :
[… 37 lines omitted …]
  [DecidablePred p] (f : ι → M) : ∑ a ∈ s with p a, f a = ∑ a ∈ s, if p a then f a else 0
Set.mem_prod.{u, v} {α : Type u} {β : Type v} {s : Set α} {t : Set β} {p : α × β} : p ∈ s ×ˢ t ↔ p.1 ∈ s ∧ p.2 ∈ t
Set.iUnion_congr.{u_1, u_4} {α : Type u_1} {ι : Sort u_4} {s t : ι → Set α} (h : ∀ (i : ι), s i = t i) :
  ⋃ i, s i = ⋃ i, t i
div_le_iff₀.{u_3} {G₀ : Type u_3} [GroupWithZero G₀] [PartialOrder G₀] [MulPosReflectLT G₀] {a b c : G₀} (hc : 0 < c) :
  b / c ≤ a ↔ b ≤ a * c
Fri Jan  1 00:38:47 EST 2027
```

**2027-01-01T05:39:18Z** (+0:53:55) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; source <path>
export LEAN_NUM_THREADS=1; cd .tmp/lean; lake env printenv LEAN_PATH > search
time LEAN_PATH=$(cat search) lean -j1 Loss.lean > outLoss 2>&1; cat outLoss
```
→
```
real	0m30.630s
Loss.lean:30:4: error: Type mismatch: After simplification, term
  HasDerivAt.sub (HasDerivAt.log (HasDerivAt.const_add 1 (hasDerivAt_id' y)) (LT.lt.ne' hpos))
    (HasDerivAt.sub (hasDerivAt_id' y) (HasDerivAt.div_const (HasDerivAt.pow (hasDerivAt_id' y) 2) 2))
 has type
  @HasDerivAt ℝ DenselyNormedField.toNontriviallyNormedField ℝ Real.normedAddCommGroup.toAddCommGroup
    RCLike.toInnerProductSpaceReal.toModule PseudoMetricSpace.toUniformSpace.toTopologicalSpace ⋯
    ((fun y => Real.log (1 + y)) - ((fun x => x) - fun x => x ^ 2 / 2)) ((1 + y)⁻¹ - (1 - y)) y
but is expected to have type
  @HasDerivAt ℝ DenselyNormedField.toNontriviallyNormedField ℝ Real.instAddCommGroup Semiring.toModule
    PseudoMetricSpace.toUniformSpace.toTopologicalSpace ⋯ (fun y => Real.log (1 + y) - (y - y ^ 2 / 2))
    ((1 + y)⁻¹ - (1 - y)) y
```

**2027-01-01T05:40:00Z** (+0:54:37) **CMD** (exit 0)

```
[wrote file .tmp/lean/Tiling.lean, 100 lines]
source <path> cd .tmp/lean; head -20 outLoss; date
time LEAN_PATH=$(cat search) lean -j1 Tiling.lean > outTiling 2>&1; head -38 outTiling
```
→
```
Loss.lean:30:4: error: Type mismatch: After simplification, term
  HasDerivAt.sub (HasDerivAt.log (HasDerivAt.const_add 1 (hasDerivAt_id' y)) (LT.lt.ne' hpos))
    (HasDerivAt.sub (hasDerivAt_id' y) (HasDerivAt.div_const (HasDerivAt.pow (hasDerivAt_id' y) 2) 2))
 has type
  @HasDerivAt ℝ DenselyNormedField.toNontriviallyNormedField ℝ Real.normedAddCommGroup.toAddCommGroup
    RCLike.toInnerProductSpaceReal.toModule PseudoMetricSpace.toUniformSpace.toTopologicalSpace ⋯
    ((fun y => Real.log (1 + y)) - ((fun x => x) - fun x => x ^ 2 / 2)) ((1 + y)⁻¹ - (1 - y)) y
but is expected to have type
  @HasDerivAt ℝ DenselyNormedField.toNontriviallyNormedField ℝ Real.instAddCommGroup Semiring.toModule
    PseudoMetricSpace.toUniformSpace.toTopologicalSpace ⋯ (fun y => Real.log (1 + y) - (y - y ^ 2 / 2))
    ((1 + y)⁻¹ - (1 - y)) y
Fri Jan  1 00:39:30 EST 2027
real	0m30.005s
```

**2027-01-01T05:40:19Z** (+0:54:56) **MSG**

> Lean verified the tiling argument for arbitrary finite families of three-dimensional boxes, including repeated boxes and shared boundaries. The Python audit checks the concrete vertex sums. Lean proves why equality of those sums gives the required coverage.

**2027-01-01T05:40:31Z** (+0:55:08) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; source <path>
cd .tmp/lean
sed -i 's/simpa \[f\] using (/simpa [f, Pi.sub_def] using! (/; /^end W3$/d' Loss.lean
[appended to file Loss.lean, 36 lines]
head -12 outTiling; date; time LEAN_PATH=$(cat search) lean -j1 Loss.lean > outLoss 2>&1; head -38 outLoss
```
→
```
Fri Jan  1 00:39:57 EST 2027
real	0m34.672s
```

**2027-01-01T05:41:03Z** (+0:55:40) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; wc -c .tmp/lean/outLoss .tmp/lean/outRef; head -1 .tmp/replay_ubsan_B.txt; tail -1 .tmp/serialA/group2.l …
```
→
```
Fri Jan  1 00:41:03 EST 2027
0 .tmp/lean/outLoss
0 .tmp/lean/outRef
0 total
group 0  boxes 9596  deepest 12  panels 937089  volume 4095/4096
roots 7200 leaves 7535 failed 0 depth 2 upper -1.52377e-13 elapsed 398.35
```

**2027-01-01T05:41:27Z** (+0:56:04) **PATCH** apply_patch: submission/writeup.tex (update, +20/-25 lines)

**2027-01-01T05:41:33Z** (+0:56:10) **MSG**

> The shorter loss comparison passed Lean. It keeps the actual logarithm parameter fixed, uses a tangent bound, and needs only positivity of the physical trace. I’ve incorporated it into the hand proof and kept the same certified endpoint range.

**2027-01-01T05:41:37Z** (+0:56:14) **CMD** (exit 0)

```
[wrote file .tmp/lean/Reference.lean, 91 lines]
source <path> cd .tmp/lean; head -30 outLoss; date
time LEAN_PATH=$(cat search) lean -j1 Reference.lean > outRef 2>&1; head -60 outRef
```
→
```
Fri Jan  1 00:40:59 EST 2027
real	0m38.767s
```

**2027-01-01T05:42:42Z** (+0:57:19) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; ls -ld files/python; ./files/python -c 'import sys;print(sys.prefix)'; ls -l /usr/include/mpfr.h || true; date …
```
→
```
lrwxrwxrwx 1 36 Dec 31 23:45 files/python -> <path>
<path>
ls: cannot access '/usr/include/mpfr.h': No such file or directory
Fri Jan  1 00:42:42 EST 2027
106 .tmp/leanfull.out
MPFR 4.2.2 group 1
PASS 6213 bounds, 591809 panels
MPFR 4.2.2 group 2
roots 8800 leaves 9237 failed 0 depth 2 upper -2.47474e-14 elapsed 495.149
roots 8900 leaves 9337 failed 0 depth 2 upper -2.47474e-14 elapsed 499.692
23:python3 "$S/compare.py" | diff -u "$A/compare.txt" -
```

**2027-01-01T05:42:46Z** (+0:57:23) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 -c 'import sys; print(sys.prefix)'; ls -l <path> head -18 .tmp/leanfull.out; date
```
→
```
<path>
ls: cannot access '<path>': No such file or directory
ls: cannot access '<path>': No such file or directory
Lean (version 4.35.0, x86_64-unknown-linux-gnu, commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)
Fri Jan  1 00:42:46 EST 2027
```

**2027-01-01T05:43:05Z** (+0:57:42) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; set -e
sed -i 's@dep="${DEPS_PREFIX:-${CONDA_PREFIX:-/usr}}"@dep="${DEPS_PREFIX:-${CONDA_PREFIX:-$(python3 -c '"'"'import sys; print(sys.prefix)'"'"')}}"@' submission/code/build.sh submission/code/build_mpfr.sh
grep 'dep=' submission/code/build*.sh
for f in submission/code/*.sh;do bash -n "$f"; done
tectonic --only-cached --keep-logs --outdir .tmp/tex submission/writeup.tex > .tmp/tex/build.log 2>&1
grep -Ei 'Overfull|Error|undefined|multiply defined' .tmp/tex/writeup.log || echo "Standalone display widths and labels checked"
pdfinfo .tmp/tex/writeup.pdf|rg 'Pages|Page size'
pdftotext -layout .tmp/tex/writeup.pdf .tmp/tex/writeup.txt
preview=$(python3 submission/code/preview_paper.py)
echo "$preview" > .tmp/preview-path
[… 5 more command lines]
date
```
→
```
submission/code/build.sh:    dep=${DEPS_PREFIX:-${CONDA_PREFIX:-/usr}}
submission/code/build_mpfr.sh:dep=${DEPS_PREFIX:-${CONDA_PREFIX:-/usr}}
Package: infwarerr 2019/12/03 v1.5 Providing info/warning/error messages (HO)
Pages:           19
Page size:       612 x 792 pts (letter)
Package: infwarerr 2019/12/03 v1.5 Providing info/warning/error messages (HO)
Pages:           99
Page size:       612 x 792 pts (letter)
Fri Jan  1 00:43:05 EST 2027
```

**2027-01-01T05:43:09Z** (+0:57:46) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; tail -20 .tmp/leanfull.out; tail -1 .tmp/replay_ubsan_B.txt; python3 - [inline script, 4 lines]
grep 'dep=' submission/code/build*.sh; rg '^\\(section|subsection)' submission/writeup.tex |wc -l
```
→
```
Fri Jan  1 00:43:09 EST 2027
Lean (version 4.35.0, x86_64-unknown-linux-gnu, commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)
W3.lean:305:59: error: expected ';' or line break
'W3.counts_equal' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.tiling' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.pointwise' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.final_error' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.corner_value' does not depend on any axioms
MPFR 4.2.2 group 2
submission/code/build.sh:    dep="${DEPS_PREFIX:-${CONDA_PREFIX:-$(python3 -c 'import sys; print(sys.prefix)')}}"
submission/code/build_mpfr.sh:dep="${DEPS_PREFIX:-${CONDA_PREFIX:-$(python3 -c 'import sys; print(sys.prefix)')}}"
11
```

**2027-01-01T05:43:15Z** (+0:57:52) **CMD** (exit 0)

```
[wrote file .tmp/lean/Combined, 50 lines]
{
cat .tmp/lean/Tiling.lean
echo 'end'; echo
sed -e '1d' -e '$d' .tmp/lean/Loss.lean
sed -e '1,4d' -e '$d' .tmp/lean/Reference.lean
cat .tmp/lean/Combined
} > submission/code/W3.lean
[wrote file submission/code/lean.sh, 14 lines]
chmod +x submission/code/lean.sh
[… 4 more command lines]
date; time bash submission/code/lean.sh > .tmp/leanfull.out 2>&1; cat .tmp/leanfull.out
```
→
```
5:noncomputable section
6:namespace W3
100:end W3
101:end
107:noncomputable section
108:namespace W3
309:end W3
[… 3 lines omitted …]
Lean (version 4.35.0, x86_64-unknown-linux-gnu, commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)
W3.lean:305:59: error: expected ';' or line break
'W3.counts_equal' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.tiling' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.pointwise' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.final_error' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.corner_value' does not depend on any axioms
```

**2027-01-01T05:43:23Z** (+0:58:00) **MSG**

> The revised proof builds as a 19-page standalone document and inside a disposable copy of the full manuscript. Both builds resolved the references and fit the displays within the page width. I’ll inspect the rendered formula tables and finish checking the optional Lean supplement.

**2027-01-01T05:43:23Z** (+0:58:00) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; python3 - [inline script, 6 lines]
grep -nE 'Overfull|undefined|multiply defined|unresolved' .tmp/tex/writeup.log "$(cat .tmp/preview-path)/main.log"|head
tail -2 .tmp/serialA/group2.log; tail -1 .tmp/replay_ubsan_B.txt
```
→
```
Fri Jan  1 00:43:23 EST 2027
writeup.txt questions 0
1 Global spin comparison at positive information
14 Table 1: The two optical bounds. A change of formula at a cutoff selects a
15 Table 2: Translation of the measurement and the two special regions. The l
16 strict signs of Table 2 and t > 0. A log loss is considered only for
main.txt questions 0
89
90
roots 9400 leaves 9871 failed 0 depth 2 upper -2.7196e-15 elapsed 535.087
roots 9500 leaves 9971 failed 0 depth 2 upper -2.7196e-15 elapsed 540.055
MPFR 4.2.2 group 2
```

**2027-01-01T05:43:29Z** (+0:58:06) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; pdftoppm -png -f 14 -l 15 -scale-to 920 .tmp/tex/writeup.pdf .tmp/tex/stand
pdftoppm -png -f 89 -l 90 -scale-to 900 "$(cat .tmp/preview-path)/main.pdf" .tmp/tex/integrated
ls .tmp/tex/*.png; date
```
→
```
.tmp/tex/integrated-89.png
.tmp/tex/integrated-90.png
.tmp/tex/stand-14.png
.tmp/tex/stand-15.png
Fri Jan  1 00:43:29 EST 2027
```

**2027-01-01T05:43:32Z** (+0:58:09) **IMG** .tmp/tex/stand-14.png

**2027-01-01T05:43:32Z** (+0:58:09) **IMG** .tmp/tex/stand-15.png

**2027-01-01T05:43:32Z** (+0:58:09) **IMG** .tmp/tex/integrated-89.png

**2027-01-01T05:43:32Z** (+0:58:09) **IMG** .tmp/tex/integrated-90.png

**2027-01-01T05:43:42Z** (+0:58:19) **CMD** (exit 143)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; set -e; date; bash submission/code/build.sh; bash submission/code/build_mpfr.sh
for project in A B; do
  reference="$PWD/submission/code/outputs"
  if [ "$project" = B ]; then export W3_EXE="$PWD/.tmp/w3/verify_mpfr"; reference=$reference/mpfr; fi
  target=".tmp/serial$project"
  date; OMP_NUM_THREADS=1 bash submission/code/run.sh "$target" > .tmp/serial$project.log
  (cd "$target" && sha256sum -c "$reference/signs.sha256" && cmp signs.sha256 "$reference/signs.sha256")
  date
done
```
→
```
Fri Jan  1 00:25:06 EST 2027
Built .tmp/w3/verify
Fri Jan  1 00:25:15 EST 2027
```

**2027-01-01T05:44:05Z** (+0:58:42) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; ./files/python - [inline script, 29 lines]
set -e
export W3_REPLAY_ONLY=1 W3_SANITIZE=1
bash submission/code/build.sh
.tmp/w3/replay 2 submission/code/outputs/group2.tsv 17580
bash submission/code/build_mpfr.sh
.tmp/w3/replay_mpfr 3 submission/code/outputs/mpfr/group3.tsv 5
date
export OMP_NUM_THREADS=5
time bash submission/code/replay.sh submission/code/outputs .tmp/w3/replay >.tmp/replay_ubsan_A.txt
[… 5 more command lines]
date
```
→
```
Built .tmp/w3/replay
FLINT 3.6.0 group 2 line 17580
PASS 1 bounds, 719 panels
Built .tmp/w3/replay_mpfr
MPFR 4.2.2 group 3 line 5
PASS 1 bounds, 139 panels
Fri Jan  1 00:29:00 EST 2027
[… 13 lines omitted …]
MPFR 4.2.2 group 1
PASS 6213 bounds, 591809 panels
MPFR 4.2.2 group 2
PASS 17862 bounds, 4143574 panels
MPFR 4.2.2 group 3
PASS 132 bounds, 14487 panels
Fri Jan  1 00:44:05 EST 2027
```

**2027-01-01T05:44:06Z** (+0:58:43) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; nl -ba submission/code/W3.lean | sed -n '296,310p'; sed -i '300,304s/$/;/' submission/code/W3.lean
bash -n submission/code/build.sh && bash -n submission/code/build_mpfr.sh
time bash submission/code/lean.sh > .tmp/leanfull2.out 2>&1 && cat .tmp/leanfull2.out || tail -30 .tmp/leanfull2.out
```
→
```
   296	  linarith only [hq, hH, hc, a, b]
   297
   298	/-- Value at K=v=0 after the removable factors have been canceled. -/
   299	theorem corner_value (t : ℝ) (ht : 0 ≤ t) :
   300	    let a := 1-t
   301	    let w := 1 - 2*t^2/(1+t)
   302	    let u := t*(2*t-1)/(1+t)^2
[… 8 lines omitted …]
real	0m50.697s
Lean (version 4.35.0, x86_64-unknown-linux-gnu, commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)
'W3.counts_equal' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.tiling' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.pointwise' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.final_error' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.corner_value' depends on axioms: [propext, Classical.choice, Quot.sound]
```

**2027-01-01T05:45:06Z** (+0:59:43) **MSG**

> Both instrumented replays passed every stored bound. One additional single-worker search was interrupted during group 2, so I’ve restarted that check in smaller batches. I’ll compare the reassembled results byte for byte with the eight-worker files.

**2027-01-01T05:45:06Z** (+0:59:43) **CMD** (exit 0)

```
[wrote file submission/code/repeat.py, 101 lines]
cp .tmp/leanfull2.out submission/code/outputs/lean.txt
cp .tmp/replay_ubsan_A.txt submission/code/outputs/replay.txt
cp .tmp/replay_ubsan_B.txt submission/code/outputs/mpfr/replay.txt
date; for log in .tmp/serial{A,B}/band*.log .tmp/serialB/group*.log; do echo "$log"; tail -1 "$log"; done
```
→
```
Fri Jan  1 00:45:06 EST 2027
.tmp/serialA/band0.log
roots 1600 leaves 1674 failed 0 depth 2 upper -1.16741e-08 elapsed 59.2256
.tmp/serialA/band1.log
roots 1000 leaves 1060 failed 0 depth 2 upper -2.58774e-07 elapsed 30.9177
.tmp/serialB/band0.log
roots 100 leaves 120 failed 0 depth 2 upper -8.12232e-05 elapsed 9.66136
[… 3 lines omitted …]
roots 100 leaves 119 failed 0 depth 2 upper -1.03822e-05 elapsed 9.51953
.tmp/serialB/group0.log
MPFR 4.2.2 prec 160 workers 1 group 0 stride 1 offset 0
.tmp/serialB/group1.log
MPFR 4.2.2 prec 160 workers 1 group 1 stride 1 offset 0
.tmp/serialB/group3.log
wall_seconds 28.206
```

**2027-01-01T05:45:16Z** (+0:59:53) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; python3 - [inline script, 3 lines]
rg 'W8|in Lean|Lean ' files/paper/{main,app_status,guide,app_cert}.tex |cut -c1-98|grep -i lean; rg '`?three|six|five|lean|Lean' submission/{report,paper_changes}.md submission/code/{README.md,preview_paper.py} | cut -c1-115 | head -25
```
→
```
Fri Jan  1 00:45:16 EST 2027
Lean (version 4.35.0, x86_64-unknown-linux-gnu, commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)
'W3.counts_equal' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.tiling' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.pointwise' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.final_error' depends on axioms: [propext, Classical.choice, Quot.sound]
'W3.corner_value' depends on axioms: [propext, Classical.choice, Quot.sound]
[… 8 lines omitted …]
submission/report.md:Both new runs used 33,671 ordinary leaves and 132 derivative boxes with the same endpoints, mo
submission/report.md:The remaining trust assumptions are the stated mathematical inputs, correct translation into t
submission/code/preview_paper.py:"""Apply the six integration edits to a private, disposable copy.
submission/code/README.md:The audits take about six seconds per backend here. `audit.py` parses the hexadecimal str
submission/code/README.md:`compare.py` recomputes maxima, counts and comparisons between the three runs, with outwa
submission/code/README.md:* Each `groupN.tsv` is a whitespace-separated table without a header. A row contains the
submission/code/README.md:`preview_paper.py` applies the six edits in `../paper_changes.md` to a new private tempor
```

**2027-01-01T05:46:12Z** (+1:00:49) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 72 lines]
cp submission/report.md report.md
date
for f in .tmp/serial{A,B}/band*.log;do tail -1 "$f"; done
```
→
```
Fri Jan  1 00:46:12 EST 2027
roots 3000 leaves 3134 failed 0 depth 2 upper -4.58934e-12 elapsed 122.644
roots 2300 leaves 2405 failed 0 depth 2 upper -9.4984e-10 elapsed 96.3993
roots 1000 leaves 1052 failed 0 depth 2 upper -8.78829e-08 elapsed 73.4193
roots 1000 leaves 1051 failed 0 depth 2 upper -3.34146e-08 elapsed 70.8016
roots 1000 leaves 1049 failed 0 depth 2 upper -6.28564e-08 elapsed 75.2235
[1 line(s) removed]
```

**2027-01-01T05:46:38Z** (+1:01:15) **MSG**

> The Lean supplement now also verifies the reference-row sign, the canceled corner value, and the final small-ratio inequality under their stated hypotheses. I added a seventh manuscript edit to describe those checks and make clear which optical and numerical steps remain outside Lean.

**2027-01-01T05:46:39Z** (+1:01:16) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; grep -E '^([[:lower:]_]+dir|prefix|exec_prefix|CC |CFLAGS|CONF|builddir|INSTALL|LDFLAGS|[^#[:space:]]*[s …
```
→
```
Fri Jan  1 00:46:38 EST 2027
prefix:=.tmp/w3/native
exec_prefix:=${prefix}
SHARED:=1
CFLAGS=$(if $(filter inlines.c,$(notdir $<)),$(filter-out -Wmissing-prototypes,$(_CFLAGS)),$(_CFLAGS))
EXTRA_SHARED_FLAGS:=-Wl,-soname,libflint.so.24 $(foreach path, $(sort $(GMP_LIB_PATH) $(MPFR_LIB_PATH) $(BLAS_LIB_PATH) $(GC_LIB_PATH) $(NTL_LIB_PATH)), -Wl,-rpath,$(path))
[… 14 lines omitted …]
52M	.tmp/cache
MPFR 4.2.2 prec 160 workers 1 group 0 stride 1 offset 0
roots 300 leaves 1285 failed 0 depth 6 upper -1.41487e-05 elapsed 111.342
W8 uses an independent Arb interval calculation with an exact tiling audit and an analytic endpoint proof. A second calculation using MPFR endpoints checked the same formulas. Selected proof steps were checked in Lean. T …
9:The Lean checks with Mathlib include \texttt{Threshold.fiber} for S3 and \texttt{Threshold.factor}
# Integration into the paper
**No W8 statement needs weakening or qualification beyond its existing hypotheses.** The following seven edits integrate the independent proof and keep descriptions of its arithmetic accurate. The count in `result.json`  …
[1 line(s) removed]
```

**2027-01-01T05:47:02Z** (+1:01:39) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; rg '^(CC|_CFLAGS|MERGED|STATIC|SHARED|[SL]?OBJS|INSTALL_DIRS|install:|[LIBDATINCLUDERO]+DIR|FLINT_DIR|FL …
```
→
```
Fri Jan  1 00:47:02 EST 2027
FLINT_DIR:=.
FLINT_LIB_FULL:=libflint.so.24.0.0
INCLUDEDIR:=${prefix}/include
LIBDIR:=${exec_prefix}/lib
BINDIR:=${exec_prefix}/bin
CC:=gcc
[… 9 lines omitted …]
SHARED_LIB_DEPS:=$(MERGED_LOBJS)
MERGED_OBJS:=$(foreach dir, $(DIRS),$(BUILD_DIR)/$(dir)_merged.o)
STATIC_LIB_DEPS:=$(OBJS)
STATIC_LIB_DEPS:=$(MERGED_OBJS)
install: library | $(INSTALL_DIRS)
MPFR 4.2.2 prec 160 workers 1 group 0 stride 1 offset 0
-rw-r--r-- 1 64273 Jan  1 00:46 submission/writeup.tex
```

**2027-01-01T05:47:06Z** (+1:01:43) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; set -e
d=$(cat .tmp/preview-path)
tectonic --only-cached --keep-logs --outdir .tmp/tex submission/writeup.tex >.tmp/tex/build.log 2>&1
(cd "$d" && tectonic --only-cached --keep-logs main.tex >build.out 2>&1)
for pdf in .tmp/tex/writeup "$d/main"; do
 grep -iE 'Overfull|undefined|multiply defined|unresolved|^!' "$pdf.log" && exit 3 || true
 pdfinfo "$pdf.pdf"|rg 'Pages|Page size'
 pdftotext -layout "$pdf.pdf" "$pdf.txt"
 grep -nF '??' "$pdf.txt" && exit 4 || true
done
[… 3 more command lines]
date
```
→
```
Pages:           18
Page size:       612 x 792 pts (letter)
Pages:           99
Page size:       612 x 792 pts (letter)
14 4657 Table 1: The two optical bounds. A change of formula at a cutoff
15 3839   1. For T > 3/8 throughout a segment with 1 − tE bounded away f
Fri Jan  1 00:47:06 EST 2027
```

**2027-01-01T05:47:15Z** (+1:01:52) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; pdftoppm -f 14 -l 14 -png -scale-to 1110 submission/writeup.pdf .tmp/tex/compact
date; for f in .tmp/serial{A,B}/band*.log .tmp/serialB/group{0,1}.log;do tail -1 "$f";done
```
→
```
Fri Jan  1 00:47:15 EST 2027
roots 4200 leaves 4394 failed 0 depth 2 upper -1.52377e-13 elapsed 186.147
roots 3200 leaves 3349 failed 0 depth 2 upper -2.74654e-12 elapsed 156.501
roots 1700 leaves 1777 failed 0 depth 2 upper -2.57403e-10 elapsed 136.526
roots 1700 leaves 1776 failed 0 depth 2 upper -3.23741e-10 elapsed 133.437
roots 1600 leaves 1670 failed 0 depth 2 upper -7.41735e-10 elapsed 131.15
MPFR 4.2.2 prec 160 workers 1 group 0 stride 1 offset 0
roots 500 leaves 1730 failed 0 depth 6 upper -1.41487e-05 elapsed 148.084
```

**2027-01-01T05:47:15Z** (+1:01:52) **IMG** .tmp/tex/compact-14.png

**2027-01-01T05:47:25Z** (+1:02:02) **CMD** (exit 143)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; export OMP_DYNAMIC=false OMP_NUM_THREADS=1
.tmp/w3/verify 2 .tmp/serialA/band0.tsv 2 0 > .tmp/serialA/band0.txt 2>.tmp/serialA/band0.log && cat .tmp/serialA/band0.txt
date
```
→
```
Fri Jan  1 00:44:07 EST 2027
```

**2027-01-01T05:47:28Z** (+1:02:05) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; (cd .tmp/w3/flint-3.6.0; ./configure --help |grep -E 'debug|merge|shared|static|prof|doc|rpath|optimize|avx';  …
date; ls -l submission/code/outputs/{,mpfr/}replay.txt; cat progress.md |tail -4
```
→
```
  --enable-static[=PKGS]  build static libraries [default=no]
  --enable-shared[=PKGS]  build shared libraries [default=yes]
                          optimize for fast installation [default=yes]
  --enable-debug          Compile FLINT with debug information [default=yes]
  --enable-avx2           Enable AVX2 instructions [default=no]
  --enable-avx512         Enable AVX512 instructions [default=no]
                          shared library versioning (aka "SONAME") variant to
[… 20 lines omitted …]
endif
endif
Fri Jan  1 00:47:28 EST 2027
-rw-r--r-- 1 1451 Jan  1 00:45 submission/code/outputs/mpfr/replay.txt
-rw-r--r-- 1 1454 Jan  1 00:45 submission/code/outputs/replay.txt
## 2027-01-01 00:35 EST
[1 line(s) removed]
```

**2027-01-01T05:47:44Z** (+1:02:21) **CMD** (exit 143)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; set -e; date; export OMP_NUM_THREADS=1 OMP_DYNAMIC=false
.tmp/w3/verify 3 .tmp/serialA/group3.tsv >.tmp/serialA/group3.txt 2>.tmp/serialA/group3.log
.tmp/w3/verify 2 .tmp/serialA/band1.tsv 2 1 > .tmp/serialA/band1.txt 2>.tmp/serialA/band1.log
cat .tmp/serialA/band1.txt; date
```
→
```
Fri Jan  1 00:44:20 EST 2027
```

**2027-01-01T05:47:44Z** (+1:02:21) **CMD** (exit 143)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; set -e; date; export OMP_NUM_THREADS=1 OMP_DYNAMIC=false
dest=.tmp/serialB
mkdir -p "$dest"
run_single_group(){
 .tmp/w3/verify_mpfr "$1" "$dest/group$1.tsv" >"$dest/group$1.txt" 2>"$dest/group$1.log"
 cmp "$dest/group$1.tsv" "submission/code/outputs/mpfr/group$1.tsv"
 cmp "$dest/group$1.txt" "submission/code/outputs/mpfr/group$1.txt"
 echo "Group $1 matches"
}
run_single_group 0 & a=$!
[… 9 more command lines]
cat "$dest"/band?.txt; date
```
→
```
Fri Jan  1 00:44:27 EST 2027
Group 3 matches
```

**2027-01-01T05:47:50Z** (+1:02:27) **MSG**

> The two expression tables now fit together on one page in the standalone PDF. One repeat batch was interrupted before it wrote its leaf file. I’m rerunning it and will count only complete batches that match the archived results. The original full sweeps and both detached replays are already complete.

**2027-01-01T05:55:54Z** (+1:10:31) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_DYNAMIC=false
set -e; date; .tmp/w3/verify 2 .tmp/serialA/band0.tsv 2 0 > .tmp/serialA/band0.txt 2>.tmp/serialA/band0.log
cat .tmp/serialA/band0.txt; date
```
→
```
Fri Jan  1 00:47:50 EST 2027
group 2 roots 8432 visits 9410 leaves 8921 failures 0 depth 2 panels 2075827 attempted 2307982 preliminary 2307982 kept 1829407 upper -0x1.08abc4032beb7p-73 other -0x1.08abc4032beb7p-73
Fri Jan  1 00:55:54 EST 2027
```

**2027-01-01T05:55:54Z** (+1:10:31) **CMD** (exit 1)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; set -e -o pipefail; date
(python3 submission/code/repeat.py arb .tmp/serialA --reuse && python3 submission/code/repeat.py mpfr .tmp/serialB --reuse) |tee .tmp/repeat_out.txt
date
```
→
```
Fri Jan  1 00:55:54 EST 2027
Traceback (most recent call last):
  File "submission/code/repeat.py", line 101, in <module>
    main()
  File "submission/code/repeat.py", line 91, in main
repeat arb
    combine(dest,stride)
  File "submission/code/repeat.py", line 46, in combine
    batches=[by_root(dest/f'band{i}',stride,i) for i in range(stride)]
  File "submission/code/repeat.py", line 46, in <listcomp>
    batches=[by_root(dest/f'band{i}',stride,i) for i in range(stride)]
  File "submission/code/repeat.py", line 28, in by_root
    require(info['group']=='2' and info['failures']=='0','shard failure')
KeyError: 'group'
```

**2027-01-01T05:56:18Z** (+1:10:55) **MSG**

> The first restarted batch completed with all 8,921 leaves accepted. Other background jobs stopped before producing complete summaries, so I’m putting the remaining single-worker checks under one monitored command. The comparison will require exact matches for all leaf files, summaries, and audit outputs.

**2027-01-01T06:07:00Z** (+1:21:37) **MSG**

> The single-worker Arb check reproduced all four leaf tables, all four group summaries, and the tiling audit byte for byte. The MPFR comparison is still running.

**2027-01-01T06:07:53Z** (+1:22:30) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_DYNAMIC=false
set -e -o pipefail
date
python3 - [inline script, 14 lines]
for i in 0 1 3; do cmp ".tmp/serialA/group$i.tsv" "submission/code/outputs/group$i.tsv"; done
.tmp/w3/verify 2 .tmp/serialA/band1.tsv 2 1 >.tmp/serialA/band1.txt 2>.tmp/serialA/band1.log & aid=$!
python3 submission/code/repeat.py mpfr .tmp/serialB --jobs 5 > .tmp/repeat-mpfr.txt & bid=$!
wait "$aid"
date
python3 submission/code/repeat.py arb .tmp/serialA --reuse |tee .tmp/repeat-arb.txt
[… 4 more command lines]
date
```
→
```
Fri Jan  1 00:56:19 EST 2027
Fri Jan  1 01:04:15 EST 2027
repeat arb
  assembled 16864 ordered roots from 2 batches for group 2
  identical group0.tsv
  identical group1.tsv
  identical group2.tsv
[… 13 lines omitted …]
  identical group0.txt
  identical group1.txt
  identical group2.txt
  identical group3.txt
  identical audit.txt
PASS full single-worker output identical
Fri Jan  1 01:07:53 EST 2027
```

**2027-01-01T06:08:01Z** (+1:22:38) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; tail -3 .tmp/serialB/band2.log; sed -n '1,20p' submission/code/build.sh; sed -n '416,451p' .tmp/w3/flint …
```
→
```
Fri Jan  1 01:08:01 EST 2027
roots 5500 leaves 5822 failed 0 depth 2 upper -2.90781e-22 elapsed 657.948
roots 5600 leaves 5930 failed 0 depth 2 upper -3.95328e-23 elapsed 673.641
wall_seconds 675.896
#!/usr/bin/env bash
# Run from the workspace root. All downloads are public library packages.
set -eu -o pipefail
[… 55 lines omitted …]
    else fmpz_c="src/fmpz/link/fmpz_single.c"; fi
group 2 roots 8432 visits 9410 leaves 8921 failures 0 depth 2 panels 2075827 attempted 2307982 preliminary 2307982 kept 1829407 upper -0x1.08abc4032beb7p-73 other -0x1.08abc4032beb7p-73
-rw-r--r-- 1 203K Jan  1 00:47 submission/writeup.pdf
wall_seconds 653.728
wall_seconds 416.513
wall_seconds 26.7484
Fri Jan  1 01:08:01 EST 2027
```

**2027-01-01T06:08:24Z** (+1:23:01) **MSG**

> The MPFR single-worker files also matched byte for byte. I’ll make one more portability check by compiling FLINT from its verified source release and rerunning the Arb certificate against that build. This tests the alternative to the prebuilt Python wheel.

**2027-01-01T06:08:24Z** (+1:23:01) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 7 lines]
[wrote file submission/code/from_source.sh, 39 lines]
chmod +x submission/code/from_source.sh
bash -n submission/code/from_source.sh; bash -n submission/code/build.sh
date; ls -l .tmp/w3/flint.tar.gz; ls -l .tmp/serialA/band*.txt; cat submission/code/outputs/repeat.txt
```
→
```
Fri Jan  1 01:08:24 EST 2027
-rw-r--r-- 1 9313139 Jan  1 00:06 .tmp/w3/flint.tar.gz
-rw-r--r-- 1 186 Jan  1 00:55 .tmp/serialA/band0.txt
-rw-r--r-- 1 186 Jan  1 01:04 .tmp/serialA/band1.txt
repeat arb
  assembled 16864 ordered roots from 2 batches for group 2
  identical group0.tsv
[… 14 lines omitted …]
  identical group3.tsv
  identical group0.txt
  identical group1.txt
  identical group2.txt
  identical group3.txt
  identical audit.txt
PASS full single-worker output identical
```

**2027-01-01T06:13:32Z** (+1:28:09) **CMD** (exit 0)

```
date; tail -1 .tmp/w3/native-proof/make.log; tail -1 .tmp/source-run.log
```
→
```
Fri Jan  1 01:13:32 EST 2027
############################################################
wall_seconds 32.994
```

**2027-01-01T06:15:32Z** (+1:30:09) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
sed -i 's/first format pass, PDF and reproducibility checks ongoing/format pass, PDF built, per-worker checks passed/' NOTES.md
[appended to file NOTES.md, 2 lines]
[appended to file progress.md, 4 lines]
date; time JOBS=8 bash submission/code/from_source.sh >.tmp/source-run.log 2>&1; rc=$?; tail -20 .tmp/source-run.log; date; exit "$rc"
```
First lines of `NOTES.md` (2 lines):
```
01:08 EST. All intended statements certify with no change to W8. New pointwise proof compares the logarithmic loss to its quadratic lower bound at the reference, using a tangent at the actual kappa. The comparison, refer
```
→
```
Fri Jan  1 01:08:44 EST 2027
real	6m47.718s
  worst line 17580, -0x1.7e55aec68f83dp-75, S, [0,1/64] [1/295147905179352825856,3/590295810358705651712] [3/16,1/4]
group 3  boxes 132  deepest 2  panels 14487  volume 1/2048
  unmatched corners 0, all upper endpoints strictly negative
  modes C=132
  worst line 6, -0x1.436661ce299e2p-5, C, [1/64,1/32] [1/128,1/64] [1/64,1/32]
[… 9 lines omitted …]
group0.txt: OK
group1.txt: OK
group2.txt: OK
group3.txt: OK
audit.txt: OK
Fri Jan  1 01:15:32 EST 2027
Fri Jan  1 01:15:32 EST 2027
```

**2027-01-01T06:15:43Z** (+1:30:20) **MSG**

> The source-built FLINT run matched all nine Arb output hashes, including the four leaf tables. I’ll document that build path and run the published instructions from a clean local copy of the submission.

**2027-01-01T06:16:09Z** (+1:30:46) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; set -e -o pipefail
S="$PWD/submission/code"; A="$S/outputs"; W="$PWD/.tmp/w3"
{ python3 "$S/timings.py" "$W/native-proof/output"; (cd "$W/native-proof/install/lib" && sha256sum libflint.so.24.0.0); (cd "$W/native-proof/output" && sha256sum -c "$A/signs.sha256"); } >"$A/native.txt"
cat "$A/native.txt"
cat submission/code/outputs/algebra*.txt |tail -6
rg -n -e 'advanced|proposed|seven|six|five|changes_count' submission/{result.json,report.md,code/preview_paper.py} |cut -c1-156
rg -n -e 'compile|MPFR' submission/code/README.md|cut -c1-124 |head -12
du -sh --exclude=files .
date
```
→
```
FLINT 3.6.0 prec 128 workers 8
  group 0 seconds 59.31
  group 1 seconds 32.994
  group 2 seconds 192.268
  group 3 seconds 2.28422
  total wall seconds for the four sweeps 286.85622
b779eaffb6d9e518c6733f94f4fde68e7d0acc78dc46f6a71dab08f6a01f4935  libflint.so.24.0.0
[… 23 lines omitted …]
83:`repeat.py` uses single-worker invocations of the same executable. Group 2 is partitioned into two batches for Arb and th
89:* `balls.hpp` uses FLINT Arb at 128-bit precision and its nonnegative `mag` bounds. `mpfr_intervals.hpp` supplies the alt
101:The tested Arb build uses the bundled FLINT 3.6.0 library in a locally installed [python-flint 0.9.0 wheel](https://pypi
103:The proof trusts correct compilation, execution, thread-local support, integer and library arithmetic, and compatible he
120:`algebra.py --legacy` adds checks of selected archived assignments to give 200 tests in total. `legacy.py` verifies the
535M	.
Fri Jan  1 01:16:09 EST 2027
```

**2027-01-01T06:16:42Z** (+1:31:19) **CMD** (exit 0)

```
[wrote file submission/code/check_certificate.sh, 33 lines]
chmod +x submission/code/check_certificate.sh
python3 - [inline script, 22 lines]
cp submission/report.md report.md
for f in submission/code/*.sh; do bash -n "$f"; done
(cd submission/code && find . -type f ! -name SHA256SUMS -print0 | LC_ALL=C sort -z | xargs -0 sha256sum >SHA256SUMS)
(cd submission && find . -type f ! -path ./SHA256SUMS -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS)
wc -l submission/{,code/}SHA256SUMS; sha256sum submission/code/outputs/{,mpfr/}signs.sha256
date
[1 line(s) removed]
```
→
```
   70 submission/SHA256SUMS
   62 submission/code/SHA256SUMS
  132 total
9f42f354e286a0f2171ed941cde646799082e1912319e978c81ffad2557d7504  submission/code/outputs/signs.sha256
e978caefeca2d2e540de9081c8026633169cb04eb305b9b892f0a9bda0edf8fb  submission/code/outputs/mpfr/signs.sha256
Fri Jan  1 01:16:42 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:17:00Z** (+1:31:37) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 8 lines]
cp submission/report.md report.md
(cd submission/code && find . -type f ! -name SHA256SUMS -print0 | LC_ALL=C sort -z | xargs -0 sha256sum >SHA256SUMS)
(cd submission && find . -type f ! -path ./SHA256SUMS -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS)
cat submission/code/README.md|head -7
ls -lh .tmp/python*whl; date
```
→
```
[]
[]
# Reproducing the W8 sign check
Run commands from the workspace root with Bash. The new proofs use `code/` and `writeup.tex` only. The two optional archive comparisons and the paper preview need the original local inputs. Results in `outputs/` are read …
For a single command use `bash submission/code/check_certificate.sh --full`. It checks the recorded data and exact identities, builds both arithmetic backends, runs both searches and requires byte-for-byte reproduction.  …
## Quick checks on the supplied data
-rw-r--r-- 1 9.7M Jan  1 00:05 .tmp/python_flint-0.9.0-cp310-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl
Fri Jan  1 01:17:00 EST 2027
```

**2027-01-01T06:17:14Z** (+1:31:51) **MSG**

> I’ve packaged a single command for the full check, `bash submission/code/check_certificate.sh --full`. I’m testing it now in a clean directory with fresh binaries, using local copies of the pinned public packages.

**2027-01-01T06:19:57Z** (+1:34:34) **CMD** (exit 0)

```
date; tail -2 "$(cat .tmp/clean_test)/.tmp/preflight.log"
```
→
```
Fri Jan  1 01:19:57 EST 2027
group 1 roots 4096 visits 8330 leaves 6213 failures 0 depth 6 panels 591809 attempted 813295 preliminary 815697 kept 348773 upper -0x1.daa5b0b43b98p-17 other -0x1.daa5b0b43b98p-17
wall_seconds 32.3928
```

**2027-01-01T06:30:33Z** (+1:45:10) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8 OMP_DYNAMIC=false
set -e -o pipefail
orig="$PWD"
clean=$(mktemp -d "$orig/.tmp/clean-XXXXXXXX")
echo "$clean" > .tmp/clean_test
cp -a submission "$clean/submission"
ln -s "$orig/files" "$clean/files"
cd "$clean"
mkdir -p .tmp/w3 .tmp/wheels
cp "$orig"/.tmp/python_flint-*.whl .tmp/wheels/
[… 10 more command lines]
date
```
→
```
Fri Jan  1 01:17:14 EST 2027
real	13m17.517s
accepted panels including corner 5686959
PASS
group0.tsv: OK
group1.tsv: OK
[… 14 lines omitted …]
MPFR 4.2.2 prec 160 workers 8
  group 0 seconds 93.5345
  group 1 seconds 52.6225
  group 2 seconds 299.179
  group 3 seconds 3.40871
  total wall seconds for the four sweeps 448.74471
Fri Jan  1 01:30:33 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:30:47Z** (+1:45:24) **MSG**

> The clean-copy check passed in 13 minutes 18 seconds. Both searches reproduced every recorded output hash, and the library versions and binary hashes matched the environment record. I’ll finish by checking the document links, labels, and manuscript edit instructions against the packaged files.

**2027-01-01T06:30:56Z** (+1:45:33) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; git status --short 2>/dev/null |head || true; du -sh .tmp submission; find submission -type f -size +100 …
```
→
```
Fri Jan  1 01:30:47 EST 2027
?? NOTES.md
?? progress.md
?? report.md
?? submission/
663M	.tmp
3.2M	submission
[… 61 lines omitted …]
  GMP 6.3.0
  GMP bits per limb 64
  MPFR 4.2.2 TLS 1
  FLINT 3.6.0
linked by verify_mpfr
   libmpfr.so.6.2.2 9cfaeb2e2139886b0021aca02d592aa175636226aa71184ad4d3e4365bfee11b
   libstdc++.so.6.0.34 d3f1293e2d2161711b793ab445cfcf579e6fd45e6dd03ae2b70ddf6be2f9c3c7
```

**2027-01-01T06:31:24Z** (+1:46:01) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; python3 - [inline script, 23 lines]
git diff --stat; date
```
→
```
Fri Jan  1 01:31:24 EST 2027
missing from writeup {'app:spin'}
missing from verdicts set()
different from JSON False
new labels omitted from change list []
edit count 7 vs 7
app_cert True
[… 2 lines omitted …]
app_status True
app_status True
guide True
app_status True
pdf source identical True
reports match True
Fri Jan  1 01:31:24 EST 2027
```

**2027-01-01T06:31:40Z** (+1:46:17) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 7 lines]
grep 'label{app:spin}' submission/writeup.tex
sed -n '112,129p' submission/code/README.md
date
```
→
```
\ifdefined\WThreePaper\else\label{app:spin}\fi
The proof trusts correct compilation, execution, thread-local support, integer and library arithmetic, and compatible headers and linked libraries. FLINT balls enclose the true value using arbitrary-precision midpoints a …
Finite binary64 values for endpoints and panel partitions are imported as exact dyadics. A mesh or branch heuristic can affect speed, never the validity of a chosen bound. The program tests an outgoing ceiling by reimpor …
## Optional historical comparison and typesetting
These commands use the supplied private source tree. Only the last two commands produce the paper preview and they keep the copy local.
'''bash
./files/python "$S/algebra.py" --legacy files/repair/code/certify.cpp | diff -u "$A/algebra_legacy.txt" -
python3 "$S/legacy.py" | diff -u "$A/legacy.txt" -
mkdir -p "$W/pdf"
tectonic --only-cached --outdir "$W/pdf" submission/writeup.tex
preview=$(python3 "$S/preview_paper.py")
(cd "$preview" && tectonic --only-cached main.tex)
'''
Fri Jan  1 01:31:40 EST 2027
```

**2027-01-01T06:31:54Z** (+1:46:31) **MSG**

> The seven replacement snippets match the temporary manuscript exactly. The verdict table and JSON agree on all 24 in-scope labels. I added the Appendix L navigation label to the standalone document as well, then kept the original manuscript label in place for the integrated build.

**2027-01-01T06:37:33Z** (+1:52:10) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8 OMP_DYNAMIC=false; set -euo pipefail
orig=$PWD
date; clean=$(cat .tmp/clean_test)
cp submission/writeup.tex submission/paper_changes.md "$clean/submission"
cd "$clean"
S="$PWD/submission/code"; W="$PWD/.tmp/w3"; A="$S/outputs"; export TMPDIR="$W"
./files/python "$S/algebra.py" --legacy files/repair/code/certify.cpp | diff -u "$A/algebra_legacy.txt" -
mkdir -p "$W/pdf"
tectonic --only-cached --keep-logs --outdir "$W/pdf" submission/writeup.tex >"$W/pdf/build.log" 2>&1
preview=$(python3 "$S/preview_paper.py")
[… 16 more command lines]
date
```
→
```
Fri Jan  1 01:31:54 EST 2027
Pages:           18
Pages:           99
Both builds passed
real	4m41.353s
old replay output identical
Fri Jan  1 01:36:44 EST 2027
real	0m48.849s
Lean axioms identical
Fri Jan  1 01:37:33 EST 2027
```

**2027-01-01T06:37:40Z** (+1:52:17) **MSG**

> The clean copy also reproduced the archived comparison and Lean output. Both PDFs rebuilt with no unresolved references or overfull displays.

**2027-01-01T06:37:40Z** (+1:52:17) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; date; cat submission/code/test_audit.py; sed -n '1,22p' submission/code/outputs/group2.txt; cat submission/cod …
```
→
```
Fri Jan  1 01:37:40 EST 2027
#!/usr/bin/env python3
"""Negative tests for the independent tiling audit using equal-volume boxes."""
from pathlib import Path
from tempfile import TemporaryDirectory
from audit import audit, require
def main():
[… 30 lines omitted …]
group 3 roots 128 visits 136 leaves 132 failures 0 depth 2 panels 14487 attempted 15010 preliminary 15010 kept 0 upper -0x1.436661ce299e2p-5 other -0x1.9d4fa5231bee7p-6
43:        need(top < Ball(-5)/128 && second < Ball(-103)/4096,"recorded partials");
46:        need(top<limit && top<=second && second<=top,"recorded sign");
?? NOTES.md
?? progress.md
?? report.md
?? submission/
```

**2027-01-01T06:38:05Z** (+1:52:42) **CMD** (exit 0)

```
[wrote file submission/code/test_replay.py, 48 lines]
set -e -o pipefail
python3 submission/code/test_replay.py |tee submission/code/outputs/test_replay.txt
clean=$(cat .tmp/clean_test)
orig=$PWD
(cd "$clean"; python3 "$orig/submission/code/test_replay.py" |diff -u "$orig/submission/code/outputs/test_replay.txt" -)
date
```
→
```
replay group 0 line 3217 column 12 accepted original, rejected one step lower
replay group 1 line 235 column 12 accepted original, rejected one step lower
replay group 2 line 17580 column 12 accepted original, rejected one step lower
replay group 3 line 6 column 12 accepted original, rejected one step lower
replay group 3 line 5 column 13 accepted original, rejected one step lower
replay_mpfr group 0 line 3217 column 12 accepted original, rejected one step lower
replay_mpfr group 1 line 235 column 12 accepted original, rejected one step lower
replay_mpfr group 2 line 17580 column 12 accepted original, rejected one step lower
replay_mpfr group 3 line 6 column 12 accepted original, rejected one step lower
replay_mpfr group 3 line 5 column 13 accepted original, rejected one step lower
PASS
Fri Jan  1 01:38:05 EST 2027
```

**2027-01-01T06:38:39Z** (+1:53:16) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 - [inline script, 21 lines]
cp submission/report.md report.md
date; wc -c submission/{writeup.tex,verdicts.md,report.md,paper_changes.md,expression_map.md}; ls .tmp |paste -s -d' ' |cut -c1-560
```
→
```
Fri Jan  1 01:38:39 EST 2027
 64453 submission/writeup.tex
  7965 submission/verdicts.md
 11457 submission/report.md
  6548 submission/paper_changes.md
 11200 submission/expression_map.md
101623 total
build cache cgNitxlu check check.cpp clean-LQGWp8Wp clean_test config.log finalA finalB flint-3.6.0 flint.tar.gz home lean leanfull.out leanfull2.out legacy-report.txt newaudit pilot0 pilot0.out pilot0.run pilot1 pilot1. …
```

**2027-01-01T06:38:58Z** (+1:53:35) **MSG**

> All ten negative controls passed. I’ve added those tests to the reproducibility guide.

**2027-01-01T06:39:20Z** (+1:53:57) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; set -e
date
preview=$(python3 submission/code/preview_paper.py)
echo "$preview" > .tmp/final-preview
tectonic --only-cached --keep-logs --outdir .tmp/tex submission/writeup.tex >.tmp/tex/build.log 2>&1
(cd "$preview" && tectonic --only-cached --keep-logs main.tex >build.log 2>&1)
for pdf in .tmp/tex/writeup "$preview/main"; do
 if grep -iE 'Overfull|undefined|multiply defined|unresolved|^!' "$pdf.log"; then exit 4;fi
 pdfinfo "$pdf.pdf" |grep Pages
 pdftotext -layout "$pdf.pdf" "$pdf.txt"
[… 12 more command lines]
date
```
→
```
Fri Jan  1 01:38:58 EST 2027
Pages:           18
Pages:           99
All 24 labels present, verdicts and JSON agree, all seven edits agree with preview, both report files agree.
72 .tmp/sha-all.log
group2.txt: OK
group3.txt: OK
audit.txt: OK
PASS supplied data and algebra
Fri Jan  1 01:39:20 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:39:32Z** (+1:54:09) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; PYTHONPATH=submission/code python3 - [inline script, 9 lines]
date
```
→
```
group 0 column 11 MPFR at least as tight 9596 other 0 same 0 total 9596
group 1 column 11 MPFR at least as tight 6213 other 0 same 0 total 6213
group 2 column 11 MPFR at least as tight 17862 other 0 same 0 total 17862
group 3 column 11 MPFR at least as tight 132 other 0 same 0 total 132
group 3 column 12 MPFR at least as tight 132 other 0 same 0 total 132
Fri Jan  1 01:39:32 EST 2027
```

**2027-01-01T06:39:40Z** (+1:54:17) **MSG**

> The MPFR upper endpoint is strictly tighter on every ordinary leaf and for both derivatives on every corner box. That makes a stronger check possible.

**2027-01-01T06:44:23Z** (+1:59:00) **CMD** (exit 0)

```
date; tail -2 .tmp/cross-arb-by-mpfr.txt
```
→
```
Fri Jan  1 01:44:23 EST 2027
PASS 6213 bounds, 591809 panels
MPFR 4.2.2 group 2
```

**2027-01-01T06:45:52Z** (+2:00:29) **CMD** (exit 0)

```
set -e
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8 OMP_DYNAMIC=false
date
clean=$(cat .tmp/clean_test)
time bash submission/code/replay.sh submission/code/outputs "$clean/.tmp/w3/replay_mpfr" > .tmp/cross-arb-by-mpfr.txt
tail -8 .tmp/cross-arb-by-mpfr.txt
date
```
→
```
Fri Jan  1 01:39:41 EST 2027
real	6m11.304s
MPFR 4.2.2 group 0
PASS 9596 bounds, 937089 panels
MPFR 4.2.2 group 1
PASS 6213 bounds, 591809 panels
MPFR 4.2.2 group 2
PASS 17862 bounds, 4143574 panels
MPFR 4.2.2 group 3
PASS 132 bounds, 14487 panels
Fri Jan  1 01:45:52 EST 2027
```

**2027-01-01T06:46:00Z** (+2:00:37) **MSG**

> MPFR verified every upper bound in the Arb files directly, including both partial derivatives on all 132 corner boxes. I’m saving that cross-check, refreshing the package hashes, and running the final integrity and format checks.

**2027-01-01T06:46:39Z** (+2:01:16) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; set -e -o pipefail
cp .tmp/cross-arb-by-mpfr.txt submission/code/outputs/cross_replay.txt
python3 - [inline script, 25 lines]
python3 submission/code/compare.py |tee submission/code/outputs/compare.txt|tail -8
cp submission/report.md report.md
(cd submission/code && find . -type f ! -name SHA256SUMS -print0 | LC_ALL=C sort -z | xargs -0 sha256sum >SHA256SUMS)
(cd submission && find . -type f ! -path ./SHA256SUMS -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS && sha256sum -c SHA256SUMS) > .tmp/sha-all.log
wc -l .tmp/sha-all.log
sha256sum submission/SHA256SUMS submission/writeup.pdf
[… 3 more command lines]
date
[1 line(s) removed]
```
→
```
MPFR strictly tighter on all 33935 recorded bounds
group    legacy       Arb          MPFR     (8 significant figures rounded up)
0    -6.4948458E-7 -8.6747002E-6 -8.6758189E-6
1    -1.2503740E-6 -1.4145589E-5 -1.4148655E-5
2    -4.9251403E-25 -3.9532481E-23 -3.9532759E-23
dK    -3.5924389E-2 -3.9477530E-2 -3.9477532E-2
dv    -2.5051380E-2 -2.5226508E-2 -2.5226508E-2
[… 3 lines omitted …]
a79831acf964f8a0d7176ab08ed343f247244f3b862a9fa1edb7b18a5bcf0fa2  submission/writeup.pdf
Fri Jan  1 01:46:23 EST 2027
group3.txt: OK
audit.txt: OK
PASS supplied data and algebra
Fri Jan  1 01:46:39 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:46:58Z** (+2:01:35) **CMD** (exit 0)

```
export HOME="$PWD/.tmp/home" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; set -e; date
python3 - [inline script, 15 lines]
git status --short; find submission -type l -ls files
cmp report.md submission/report.md
ls -lh submission; date
```
→
```
Fri Jan  1 01:46:47 EST 2027
?? NOTES.md
?? progress.md
?? report.md
?? submission/
total 348K
-rw-r--r-- 1 6.4K Jan  1 01:46 SHA256SUMS
[… 2 lines omitted …]
-rw-r--r-- 1 6.4K Jan  1 01:31 paper_changes.md
-rw-r--r-- 1 12K Jan  1 01:46 report.md
-rw-r--r-- 1 1.6K Jan  1 00:46 result.json
-rw-r--r-- 1 7.8K Jan  1 00:32 verdicts.md
-rw-r--r-- 1 203K Jan  1 01:39 writeup.pdf
-rw-r--r-- 1 63K Jan  1 01:38 writeup.tex
Fri Jan  1 01:46:58 EST 2027
```

**2027-01-01T06:47:26Z** (+2:02:03) **MSG** (final)

> **Verdict: airtight.** W8 is independently certified as stated, conditional on the paper’s F1, F8, W1 and W7 inputs. No weakening of the main theorem is required by W3.
>
> - Arb and MPFR verified 33,671 ordinary boxes and 132 derivative boxes, with zero unresolved cases.
> - Exact rational audits established full coverage. MPFR independently confirmed every recorded Arb bound.
> - The analytic proof extends through \(a/q\le2^{-60}\), overlapping the computational region.
> - The archived certificate reproduced successfully. Selected mathematical arguments also passed Lean.
>
> The [report](submission/report.md), [replacement proof PDF](submission/writeup.pdf), [verdicts](submission/verdicts.md), [expression map](submission/expression_map.md), [proposed edits](submission/paper_changes.md), and [reproduction guide](submission/code/README.md) are complete.
>
> The original manuscript remains unchanged. Other workstreams’ mathematical dependencies remain outside this verdict.
