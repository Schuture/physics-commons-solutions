# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2027-01-01 04:45:23Z, end 2027-01-01 06:50:56Z (UTC; 2.09 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2027-01-01T04:45:30Z** (+0:00:07) **MSG**

> I’ll start by mapping the closed-branch claims to the paper, repairs, and reviews. Then I’ll work through the proofs and build independent checks, keeping the paper and all generated files inside this run directory.

**2027-01-01T04:46:21Z** (+0:00:58) **CMD** (exit 0)

```
[wrote file NOTES.md, 13 lines]
date
[1 line(s) removed]
```
First lines of `NOTES.md` (13 lines):
```
# W4 current verdicts (provisional)
|Scope|State|
|---|---|
|C1, C2, C3, C7|Algebra looks consistent on first read. Building independent finite representation check.|
|C4a, C4, C5, C6|Under audit. Bounded input spins need the central-binomial correction. C5 needs new proof/certificate.|
|P0, P1a, C8/P1|Under audit. Derived exact transfer change n²(h−1)/(h(h+1)).|
|C9/P2|Under audit. F''(n/m) equals minus actual quadratic mismatch. Need uniform three-range bound.|
|Evaluation, C10, S4, bits|Under audit. S1 and Appendix P are shared dependencies.|
|Closed main theorem, degrees and strip|Tentative pass pending proof audit, checks, error and cost accounting.|
## 2026-12-31 23:46 EST
Read paper A–D and relevant main/guide/status/access, mapped first review I1–I4, I12, I19–20, I26, I29, I31–32 and second review. Use independent exact Casimir check and positive polynomial certificate from original site
```
→
```
Thu Dec 31 23:46:21 EST 2026
[1 line(s) removed]
```

**2027-01-01T04:46:41Z** (+0:01:18) **MSG**

> I’ve mapped the earlier objections to the revised proofs. I’ll check the bounded-spin exception, the \(1/m\) variance coefficient, and the critical tail separately. For the finite algebra, I’ll construct the spin projectors directly so the check doesn’t depend on the paper’s formulas.

**2027-01-01T04:47:18Z** (+0:01:55) **CMD** (exit 0)

```
[wrote file .tmp/testsign.py, 15 lines]
./files/python .tmp/testsign.py; date
```
→
```
(4*t**3 + 4*t**2*v + 2*t**2 + t*v**2 + 2*t*v + v**2)/((t + 1)*(2*t + 1))
(t + 1)*(2*t + 1)*(4*t**3 + 4*t**2*v + 2*t**2 + t*v**2 + 2*t*v + v**2)
(2*t + 1)*(2*t + v)*(2*t + v + 1)*(2*t**3 + t**2*v + 5*t**2 + 2*t*v + 2*t + v)
v*(2*t + v + 1)*(2*t**3 + t**2*v + t**2 + 2*t*v + v)
(2*t + v + 1)*(4*t**5 + 4*t**4*v + 12*t**4 + t**3*v**2 + 12*t**3*v + 9*t**3 + 3*t**2*v**2 + 9*t**2*v + 2*t**2 + 3*t*v**2 + 2*t*v + v**2)
t*(2*t + v + 1)*(2*t**2 + t*v + t + v)*(2*t**2 + t*v + 5*t + v + 2)
8*t**6 + 12*t**5*v + 20*t**5 + 6*t**4*v**2 + 32*t**4*v + 14*t**4 + t**3*v**3 + 17*t**3*v**2 + 23*t**3*v + 3*t**3 + 3*t**2*v**3 + 13*t**2*v**2 + 5*t**2*v + 3*t*v**3 + 3*t*v**2 + v**3
8*t**6 + 12*t**5*v + 36*t**5 + 6*t**4*v**2 + 48*t**4*v + 46*t**4 + t**3*v**3 + 21*t**3*v**2 + 55*t**3*v + 23*t**3 + 3*t**2*v**3 + 23*t**2*v**2 + 25*t**2*v + 4*t**2 + 3*t*v**3 + 11*t*v**2 + 4*t*v + v**3 + 2*v**2
8*t**6 + 12*t**5*v + 44*t**5 + 6*t**4*v**2 + 56*t**4*v + 62*t**4 + t**3*v**3 + 23*t**3*v**2 + 71*t**3*v + 33*t**3 + 3*t**2*v**3 + 28*t**2*v**2 + 35*t**2*v + 6*t**2 + 3*t*v**3 + 15*t*v**2 + 6*t*v + v**3 + 3*v**2
(2*t + v + 1)*(32*t**10 + 80*t**9*v + 160*t**9 + 80*t**8*v**2 + 368*t**8*v + 304*t**8 + 40*t**7*v**3 + 356*t**7*v**2 + 656*t**7*v + 288*t**7 + 10*t**6*v**4 + 180*t**6*v**3 + 620*t**6*v**2 + 596*t**6*v + 146*t**6 + t**5*v …
(2*t + 1)*(2*t + v + 1)*(32*t**10 + 80*t**9*v + 176*t**9 + 80*t**8*v**2 + 432*t**8*v + 360*t**8 + 40*t**7*v**3 + 424*t**7*v**2 + 872*t**7*v + 348*t**7 + 10*t**6*v**4 + 208*t**6*v**3 + 846*t**6*v**2 + 828*t**6*v + 172*t** …
[('v', 1, 1), ('2*t + v', 1, 1), ('t', 1, 3), ('2*t + 1', 1, 3), ('2*t + v + 1', 1, 4), ('262144*t**35 + 2162688*t**34*v + 4718592*t**34 + 8388608*t**33*v**2 + 38486016*t**33*v + 39452672*t**33 + 20316160*t**32*v**3 + 14 …
4
Thu Dec 31 23:47:18 EST 2026
```

**2027-01-01T04:47:50Z** (+0:02:27) **MSG**

> The direct calculation from the two color eigenvalues reproduces all 637 positive C5 coefficients and degree 47. I’ll save a verifier that reconstructs the polynomial by exact interpolation, along with the coefficient table and the low-order terms used at criticality.

**2027-01-01T04:47:54Z** (+0:02:31) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; cat .tmp/reduce.out | head -30; date
```
→
```
Thu Dec 31 23:47:54 EST 2026
```

**2027-01-01T04:48:02Z** (+0:02:39) **CMD** (exit 0)

```
[wrote file .tmp/reduce.py, 30 lines]
./files/python -u .tmp/reduce.py > .tmp/reduce.out; cat .tmp/reduce.out
```
→
```
(-h**2 + h*t**2 - 3*h*t - t)**3
fac
1 1 1 t
1 3 2 t - 1
1 1 2 h + 1
2 1 2 h**2 - t
23 1 148 h**17*t - 4*h**16*t**3 + 19*h**16*t**2 + 2*h**16*t + 2*h**16 + 6*h**15*t**5 - 58*h**15*t**4 + 129*h**15*t**3 + 51*h**15*t**2 + 36*h**15*t + 4*h**15 - 4*h**14*t**7 + 63*h**14*t**6 - 296*h**14*t**5 + 323*h**14*t** …
[… 9 lines omitted …]
7 (h + 1)**7*(924*h**10 + 6750*h**9 + 19422*h**8 + 29691*h**7 + 27159*h**6 + 15809*h**5 + 6119*h**4 + 1617*h**3 + 290*h**2 + 31*h + 2)
8 (h + 1)**7*(792*h**10 + 6384*h**9 + 21438*h**8 + 39884*h**7 + 45957*h**6 + 34713*h**5 + 17760*h**4 + 6258*h**3 + 1498*h**2 + 223*h + 15)
9 (h + 1)**9*(495*h**8 + 3395*h**7 + 9337*h**6 + 13685*h**5 + 11955*h**4 + 6597*h**3 + 2338*h**2 + 504*h + 49)
10 (h + 1)**10*(220*h**7 + 1467*h**6 + 3853*h**5 + 5297*h**4 + 4235*h**3 + 2051*h**2 + 580*h + 75)
11 (h + 1)**12*(66*h**5 + 361*h**4 + 690*h**3 + 616*h**2 + 281*h + 57)
12 (h + 1)**13*(12*h**4 + 63*h**3 + 106*h**2 + 74*h + 21)
13 (h + 1)**16*(h + 3)
```

**2027-01-01T04:48:20Z** (+0:02:57) **CMD** (exit 0)

```
[wrote file submission/code/c5_grid.py, 75 lines]
time ./files/python submission/code/c5_grid.py submission/code/c5.csv >submission/code/c5_grid.txt; cat submission/code/c5_grid.txt; cat .tmp/reduce.out |cut -c1-225; date
```
→
```
real	0m0.368s
nonzero total_degree minimum maximum sum
637 47 4 63180258621935104 2265159627984863232
B^0 of positive side, B^{0,1,2,3} of difference: exact pass
(-h**2 + h*t**2 - 3*h*t - t)**3
fac
1 1 1 t
[… 14 lines omitted …]
8 (h + 1)**7*(792*h**10 + 6384*h**9 + 21438*h**8 + 39884*h**7 + 45957*h**6 + 34713*h**5 + 17760*h**4 + 6258*h**3 + 1498*h**2 + 223*h + 15)
9 (h + 1)**9*(495*h**8 + 3395*h**7 + 9337*h**6 + 13685*h**5 + 11955*h**4 + 6597*h**3 + 2338*h**2 + 504*h + 49)
10 (h + 1)**10*(220*h**7 + 1467*h**6 + 3853*h**5 + 5297*h**4 + 4235*h**3 + 2051*h**2 + 580*h + 75)
11 (h + 1)**12*(66*h**5 + 361*h**4 + 690*h**3 + 616*h**2 + 281*h + 57)
12 (h + 1)**13*(12*h**4 + 63*h**3 + 106*h**2 + 74*h + 21)
13 (h + 1)**16*(h + 3)
Thu Dec 31 23:48:20 EST 2026
```

**2027-01-01T04:48:33Z** (+0:03:10) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; sed '/^F=/,$d' .tmp/reduce.py > .tmp/reduce2.py
[appended to file .tmp/reduce2.py, 2 lines]
./files/python -u .tmp/reduce2.py; date
```
→
```
-(h + 1)*(-h**2 + t)*(t - 1)**2*(h**4 - h**3*t**2 + 6*h**3*t + h**2*t**4 - 6*h**2*t**3 + 12*h**2*t**2 + 2*h**2*t - h*t**4 + 8*h*t**2 - t**4 + 2*t**3 + t**2)/(-h**2 + h*t**2 - 3*h*t - t)
-(h + 1)**2*(-h**2 + t)*(t - 1)*(h**5 - h**4*t**2 + 6*h**4*t - 3*h**3*t**3 + 11*h**3*t**2 + 2*h**3*t + h**2*t**5 - 6*h**2*t**4 + 9*h**2*t**3 + 6*h**2*t**2 - 3*h*t**4 + 7*h*t**3 + h*t**2 - t**4 + 2*t**3)/(-h**2 + h*t**2 - …
(t - 1)**2*(h**12 - h**11*t**2 + 11*h**11*t + 3*h**11 - 2*h**10*t**4 - 2*h**10*t**3 + 38*h**10*t**2 + 43*h**10*t + 2*h**10 + 3*h**9*t**6 - 20*h**9*t**5 + 15*h**9*t**4 + 30*h**9*t**3 + 223*h**9*t**2 + 44*h**9*t - h**8*t** …
(t - 1)*(-h**14 + 3*h**13*t**2 - 11*h**13*t - 4*h**13 - 3*h**12*t**4 + 25*h**12*t**3 - 32*h**12*t**2 - 50*h**12*t - 5*h**12 + h**11*t**6 - 18*h**11*t**5 + 63*h**11*t**4 + 34*h**11*t**3 - 207*h**11*t**2 - 79*h**11*t - 2*h …
Thu Dec 31 23:48:33 EST 2026
```

**2027-01-01T04:48:51Z** (+0:03:28) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; command -v g++; ldconfig -p |grep -E 'gmp|flint|mpfr'; ./files/python - [inline script, 3 lines]
cat /sys/fs/cgroup/memory.max /sys/fs/cgroup/cpu.max || true; du -sh .; cat files/repair/code/clicks.txt
```
→
```
Thu Dec 31 23:48:50 EST 2026
/usr/bin/g++
	libmpfr.so.6 (libc6,x86-64) => /lib/x86_64-linux-gnu/libmpfr.so.6
	libgmp.so.10 (libc6,x86-64) => /lib/x86_64-linux-gnu/libgmp.so.10
gmpy2 None
numba ModuleSpec(name='numba', loader=<_frozen_importlib_external.SourceFileLoader object at 0x7f7b27426810>, origin='<path>', submodule_search_locations=['<path>'])
numpy ModuleSpec(name='numpy', loader=<_frozen_importlib_external.SourceFileLoader object at 0x7f7b274266c0>, origin='<path>', submodule_search_locations=['<path>'])
[… 10 lines omitted …]
4 1 4 2048 190 911744 111  |  0.1234905 0.2525004  |  0.0014395 0.0016304 | 6.14e-11 | 2.82e-20
8 8 1 1024 64 911781 222  |  0.1421612 0.2190032  |  0.0006965 0.0009102 | 4.2e-09 | 1.78e-16
8 4 2 1024 108 911782 222  |  0.1746553 0.3129058  |  0.0008147 0.001205 | 9.15e-08 | 2.39e-18
8 2 4 1024 190 911784 222  |  0.1983246 0.385701  |  0.0014008 0.0016833 | 1.75e-07 | 3.09e-19
12 12 1 512 64 911821 332  |  0.1379063 0.2192468  |  0.0006312 0.0008319 | 2.75e-09 | 1.11e-14
12 6 2 512 108 911822 332  |  0.1965916 0.3525655  |  0.0008077 0.0013527 | 6.67e-08 | 4.51e-17
12 3 4 512 190 911824 332  |  0.2471815 0.4630652  |  0.0015575 0.0018696 | 5.3e-07 | 2.18e-18
```

**2027-01-01T04:48:58Z** (+0:03:35) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 5 lines]
date
```
→
```
n*(h - 1)*(h + n)*(n - 1)*(h + n + 1)/((h + 1)**2*(h + 2)*(h + 3)) -(h + 1)*(h + 2)*(h + 3)/((h + n)*(n - 1)*(h + n + 1))
Thu Dec 31 23:48:58 EST 2026
```

**2027-01-01T04:50:01Z** (+0:04:38) **MSG**

> The degree-two projection simplifies to a correction using the number of photon pairs that share a mode. I’ll test that correction alongside the plain determinant score. The numerical comparison will include both mask TV and joint TV, with the omitted photon tail charged explicitly.

**2027-01-01T04:50:08Z** (+0:04:45) **CMD** (exit 0)

```
[wrote file submission/code/click_experiment.py, 179 lines]
time ./files/python submission/code/click_experiment.py --quick > .tmp/quick.csv; head -25 .tmp/quick.csv; date
```
→
```
m 2 k 2 elapsed 0.023
m 2 k 1 elapsed 0.006
m 4 k 4 elapsed 0.004
m 4 k 2 elapsed 0.004
m 6 k 6 elapsed 0.008
m 6 k 3 elapsed 0.008
m 8 k 8 elapsed 0.02
[… 27 lines omitted …]
2,2,1,2,4,51,0.125,deg2_mask_TV,0.08776250661,0.001048712367,0.08671379424,0.08881121897
2,2,1,2,4,51,0.125,deg2_central_L1,2.220446049e-16,1.110223025e-16,1.110223025e-16,3.330669074e-16
2,1,2,2,4,51,0.133974596,joint_ref_TV,0.2422555226,0.02553338038,0.2167221423,0.267788903
2,1,2,2,4,51,0.133974596,diagnostic,1.054711873e-15,4.579669977e-16,5.967448757e-16,1.512678871e-15
2,1,2,2,4,51,0.133974596,det_raw_L1,0.2264384107,0.02494934203,0.2014890686,0.2513877527
2,1,2,2,4,51,0.133974596,det_cap_change,0.09187318565,0.02553338038,0.06633980527,0.117406566
Thu Dec 31 23:50:08 EST 2026
```

**2027-01-01T04:50:20Z** (+0:04:57) **MSG**

> The small test run passed the normalization and tail checks through 14 modes. The full run is now averaging over Haar circuits. I’m also building an exact rational check of the two-copy and variance identities using row integrals, which avoids Monte Carlo uncertainty for those identities.

**2027-01-01T04:51:32Z** (+0:06:09) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; whereis gmp.h gmpxx.h mpfr.h; ls /usr/include/*gmp* /usr/include/x86_64-linux-gnu/*gmp* <path> 2>/dev/null; cat .tmp/timeclick; tail -5 submission/ …
```
→
```
gmp.h:
gmpxx.h:
mpfr.h:
m 2 k 2 elapsed 0.047
m 2 k 1 elapsed 0.043
m 4 k 4 elapsed 0.177
m 4 k 2 elapsed 0.161
[… 6 lines omitted …]
m 12 k 12 elapsed 43.041
Casimir n h dim blocks projected 4 2 5 9 5
Casimir n h dim blocks projected 4 3 15 45 5
Casimir n h dim blocks projected 4 4 35 165 5
Casimir n h dim blocks projected 6 1 1 1 0
Casimir n h dim blocks projected 6 2 7 13 7
Thu Dec 31 23:51:32 EST 2026
```

**2027-01-01T04:51:40Z** (+0:06:17) **CMD** (exit 0)

```
[wrote file submission/code/finite_spin.py, 205 lines]
time ./files/python -u submission/code/finite_spin.py > submission/code/finite_spin.txt; tail -10 submission/code/finite_spin.txt; cat .tmp/timeclick; date
```
→
```
real	0m19.572s
Haar n m k entries var0 var2 6 2 1 231 3043/21450 383/128700
Haar n m k entries var0 var2 6 2 2 231 1084/10725 392/32175
Haar n m k entries var0 var2 6 3 1 231 24344/75075 1532/225225
Haar n m k entries var0 var2 6 3 2 231 183944/1194375 39892/3583125
Haar n m k entries var0 var2 6 3 3 231 122648/1071875 12788/1071875
Haar n m k entries var0 var2 8 2 1 489 67219/595595 46353/6551545
[… 9 lines omitted …]
m 6 k 3 elapsed 0.741
m 8 k 8 elapsed 4.163
m 8 k 4 elapsed 4.139
m 10 k 10 elapsed 12.247
m 10 k 5 elapsed 10.618
m 12 k 12 elapsed 43.041
Thu Dec 31 23:51:40 EST 2026
```

**2027-01-01T04:52:09Z** (+0:06:46) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; awk '$1=="Haar"{s+=$10;k++} END{print s,k}' submission/code/finite_spin.txt
[wrote file progress.md, 3 lines]
sed -i 's/Algebra looks consistent on first read. Building independent finite representation check./Exact Casimir and two-row Haar computations passed. Analytic proof in preparation./;s/C5 needs new proof\/certificate./C5 exact reconstructi …
[appended to file NOTES.md, 3 lines]
date
```
First lines of `NOTES.md` (3 lines):
```
## 23:52 EST
C5 exact tensor grid interpolation and C3/C7/P0 direct algebra checks passed. The mask experiment compares both j=0 and j=2 against all-count inclusion-exclusion by mask and total-resolved determinant inversion. The exac
```
→
```
68 32
Thu Dec 31 23:52:09 EST 2026
```

**2027-01-01T04:52:27Z** (+0:07:04) **MSG**

> The exact checks passed for 32 choices of photon total, mode count, and active count. Integrating the first two Haar rows independently reproduced the compressed two-copy operator entry by entry. The projected variances also matched at every tested degree.

**2027-01-01T04:53:58Z** (+0:08:35) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; tail -14 .tmp/testsector; cat .tmp/sector.err; cat .tmp/timeclick
```
→
```
Thu Dec 31 23:53:58 EST 2026
INT 64 64 32 64 1.18393791141 1.15470053838 1.77491340905 1.53960071784 35.5096111785 632.708663464 0.77173445044
CRIT 64 64 32 32 0.0 1.14205189652 1.02680032903 0.356480107113 0.358465094888 0.243308043439 0.221370687885 0.763965338874
CRIT 64 64 32 28 -0.115942028986 1.87004684094 2.20886957615 0.855179986379 1.34167369232 0.636076111963 1.05714988592 0.76155582056
CRIT 64 64 32 36 0.106666666667 0.829171706153 0.702587172897 0.171968108775 0.147070492681 0.106923083369 0.0705948210935 0.765795958111
SECTOR 256 256 128 integer_bits 1245
SPIN 256 fixed 0 0.992645777663 nan 1.00175439367
[… 16 lines omitted …]
m 6 k 3 elapsed 0.741
m 8 k 8 elapsed 4.163
m 8 k 4 elapsed 4.139
m 10 k 10 elapsed 12.247
m 10 k 5 elapsed 10.618
m 12 k 12 elapsed 43.041
m 12 k 6 elapsed 42.906
```

**2027-01-01T04:54:01Z** (+0:08:38) **CMD** (exit 0)

```
[wrote file submission/code/sector_limits.py, 205 lines]
time ./files/python -u submission/code/sector_limits.py 16 64 256 1024 >.tmp/testsector 2>.tmp/sector.err; tail -14 .tmp/testsector; cat .tmp/sector.err; date
```
→
```
real	0m6.166s
INT 256 256 128 256 1.16131284399 1.15470053838 1.596510105 1.53960071784 42.0843113861 1030.67063167 0.781955737987
CRIT 256 256 128 128 0.0 1.09438497873 1.02680032903 0.367393002157 0.358465094888 0.24795971256 0.221370687885 0.78003217861
CRIT 256 256 128 120 -0.113475177305 1.95420953785 2.15923823423 1.02112482994 1.29753788411 0.787067300905 1.01772260743 0.779756746397
CRIT 256 256 128 136 0.108843537415 0.765296042829 0.698405587402 0.159927092274 0.144745858817 0.0928843396018 0.0691165249857 0.780272611184
SECTOR 1024 1024 512 integer_bits 4980
SPIN 1024 fixed 0 0.998156899953 nan 1.00043516113
[… 6 lines omitted …]
CRIT 1024 1024 512 496 -0.112280701754 2.03083206239 2.13588370187 1.13655741681 1.27681949489 0.885893342855 0.999250800637 0.78402300549
CRIT 1024 1024 512 528 0.109965635739 0.730665086422 0.696274494999 0.151864087041 0.143566278511 0.0817659490513 0.068368667264 0.784087062137
seconds 16 0.81
seconds 64 0.64
seconds 256 0.73
seconds 1024 3.84
Thu Dec 31 23:54:01 EST 2026
```

**2027-01-01T04:54:42Z** (+0:09:19) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; which latex pdflatex; pdflatex --version |head; kpsewhich article.cls; ls -la ~/.cache/Tectonic | head; ls -la ~/.local/share/Tectonic | head; find …
```
→
```
<path>
<path>
pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023)
kpathsea version 6.3.5
Copyright 2023 Han The Thanh (pdfTeX) et al.
There is NO warranty.  Redistribution of this software is
covered by the terms of both the pdfTeX copyright and
[… 10 lines omitted …]
drwxr-xr-x   2 3 Mar 22  2026 indexes
drwxr-xr-x   2 3 Mar 22  2026 manifests
drwxr-xr-x   2 3 Mar 22  2026 redirects
drwxr-xr-x   2 3 Mar 22  2026 urls
ls: cannot access '<path>': No such file or directory
tectonic 0.15.0Tectonic 0.15.0
Thu Dec 31 23:54:42 EST 2026
```

**2027-01-01T04:54:45Z** (+0:09:22) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; du -sh ~/.cache/Tectonic; tectonic --help | head -60; cat .tmp/time_extra .tmp/timeclick |tail -13; date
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
[… 37 lines omitted …]
m 8 k 4 elapsed 4.139
m 10 k 10 elapsed 12.247
m 10 k 5 elapsed 10.618
m 12 k 12 elapsed 43.041
m 12 k 6 elapsed 42.906
m 14 k 14 elapsed 131.629
Thu Dec 31 23:54:45 EST 2026
```

**2027-01-01T04:54:55Z** (+0:09:32) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; rg -n '\{(lem:S1|lem:S3|sec:finite|sec:bits|eq:nbhd|lem:S4|thm:open|lem:C[0-9]|eq:L0|eq:analytic)\}' files/paper/*.tex |cut -c1-245|head -70; mkdir …
```
→
```
files/paper/app_cost.tex:136:\item[\textbf{1.}] Below the size switch use the finite enumeration of Appendix~\ref{sec:bits} for the sampler. For a weight query above the switch, fix the band endpoints and one candidate b …
files/paper/app_cost.tex:172:\pf W9--W11 prove the two hypotheses of T9. In the accuracy estimate of T9 select $B$ as in P3. The estimator meets E, and the excursion proof gives the required mask sampler with a finite sw …
files/paper/app_rates.tex:42: \label{eq:analytic}
files/paper/app_rates.tex:59:At real tilt three neighboring atoms bound the modulus inside parentheses strictly below one off any fixed neighborhood of zero, uniformly by compactness. This persists for complex tilts clos …
files/paper/app_rates.tex:63:\begin{plemma}{C4}{spin scales}\label{lem:C4}
files/paper/app_rates.tex:125:\begin{plemma}{C5}{computer-assisted global rate comparison}\label{lem:C5}
files/paper/app_rates.tex:170:\begin{plemma}{C6}{second moments, computer-assisted}\label{lem:C6}
[… 17 lines omitted …]
files/paper/app_access.tex:29:Choose $\tau$ as in Appendix~\ref{sec:finite}. Read successive fractional precisions $b\ge1$ until the mean reading $\widetilde\nu$ satisfies
files/paper/app_access.tex:35:$\tfrac12\log_2 m+\log_2(1/\tau)+O(1)$, since the right side is eventually at least $\tau^2\nu/2$. A single reading at this upper bound using a known positive lower bound suffices too. One c …
files/paper/main.tex:180:The total $n=2N$ has a particularly simple law. Each squeezer emits pairs, so the generating function of $N$ is $[(1-\lambda^2)/(1-\lambda^2 u)]^{k/2}$. At fixed $n$ the Haar average is uniform o …
files/paper/main.tex:195:Here $(x)_N$ is the rising factorial and $[u^N]$ extracts one series coefficient. Set $T=1$ at vacuum. Given the plane $W=U^\dagger\C^S$ the orientation inside $S$ is uniform. Averaging over that …
files/paper/main.tex:198:To quantify the discarded dependence, treat two copies as colors. Mixing the colors decomposes the equal-number space into sectors labeled by spin $J$. The second moment of $L$ is a sum of produc …
files/paper/main.tex:204:The spin sum has quadratic decay coefficient $1/(2A)+1/C-1/B$. This coefficient vanishes exactly on the curve $\beta=1$ of \eqref{eq:transition-intro}. Lemmas~\ref{lem:C4}--\ref{lem:C6} of Append …
Thu Dec 31 23:54:55 EST 2026
```

**2027-01-01T04:55:34Z** (+0:10:11) **MSG**

> The sector calculations through \(m=1024\) agree with the repaired variance coefficient and the critical integral. They also show why the proof switches to absolute error at the boundary. I’ll include a derivation of the limiting squared error at each fixed degree, so the distinction is explicit.

**2027-01-01T04:55:40Z** (+0:10:17) **CMD** (exit 1)

```
[wrote file .tmp/latex, 3 lines]
chmod +x .tmp/latex; printf '%s\n' '\documentclass[11pt]{article}\usepackage{amsmath,amssymb,amsthm,mathtools,booktabs,geometry,hyperref}\begin{document}Hi\end{document}' > .tmp/test.tex; .tmp/latex .tmp/test.tex
```
→
```
Thu Dec 31 23:55:39 EST 2026
tail: option used in invalid context -- 3
52M	.tmp
note: using only cached resource files
note: Running TeX ...
error: fatal format file error
```

**2027-01-01T04:55:43Z** (+0:10:20) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ls -la .tmp/cache/Tectonic/formats; cat .tmp/build/test.log 2>/dev/null|tail; .tmp/latex -p .tmp/test.tex; for i in .tmp/time*; do echo $i; tail -3 …
```
→
```
total 11006
drwxr-xr-x 2 3 Mar 22  2026 .
drwxr-xr-x 8 8 Mar 22  2026 ..
-rw------- 1 24451466 Mar 22  2026 6ffe055852f8faf66c0acbe1a7fb27f87b869a90bad1204f3bf4d9683f597c7c-latex-33.fmt
note: using only cached resource files
note: Running TeX ...
error: fatal format file error
[… 7 lines omitted …]
seconds 512 0.87
seconds 1024 3.67
.tmp/timeclick
m 12 k 12 elapsed 43.041
m 12 k 6 elapsed 42.906
m 14 k 14 elapsed 131.629
Thu Dec 31 23:55:43 EST 2026
```

**2027-01-01T04:55:46Z** (+0:10:23) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; mv .tmp/cache/Tectonic/formats/*.fmt .tmp/backup.fmt; .tmp/latex .tmp/test.tex; date
```
→
```
note: using only cached resource files
note: Running TeX ...
error: fatal format file error
Thu Dec 31 23:55:46 EST 2026
```

**2027-01-01T04:55:50Z** (+0:10:27) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; type -a tectonic; ls -l "$(which tectonic)"; file "$(which tectonic)"; command -v strace; ls -l .tmp/cache/Tectonic/formats; head -c 36 .tmp/backup …
```
→
```
tectonic is <path>
-rwxr-xr-x 2 24309792 Feb  5  2024 <path>
<path> ELF 64-bit LSB pie executable, x86-64, version 1 (SYSV), dynamically linked, interpreter /lib64/ld-linux-x86-64.so.2, for GNU/Linux 2.6.18, with debug_info, not stripped
/usr/bin/strace
total 0
00000000: 5454 4e43 0000 0021 0000 3357 004c 4b3f  TTNC...!..3W.LK?
00000010: 0088 6f92 0000 2135 0000 025f 0005 e8b8  ..o...!5..._....
[… 19 lines omitted …]
test.tex
testsector
testsign.py
time_extra
time_large
time_main
timeclick
```

**2027-01-01T04:55:54Z** (+0:10:31) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; strace -f -e openat,stat -o .tmp/debug.log .tmp/latex .tmp/test.tex; grep -E 'fmt|[Tt]ectonic/|test.tex' .tmp/debug.log|tail -15; date
```
→
```
note: using only cached resource files
note: Running TeX ...
error: fatal format file error
679   openat(AT_FDCWD, ".tmp/.config/Tectonic/config.toml", O_RDONLY|O_CLOEXEC) = -1 ENOENT (No such file or directory)
679   openat(AT_FDCWD, ".tmp/cache/Tectonic/urls/https,58,,47,,47,relay.fullyjustified.net,47,default_bundle_v33.tar", O_RDONLY|O_CLOEXEC) = 3
679   openat(AT_FDCWD, ".tmp/cache/Tectonic/redirects/6ffe055852f8faf66c0acbe1a7fb27f87b869a90bad1204f3bf4d9683f597c7c.txt", O_RDONLY|O_CLOEXEC) = 3
679   openat(AT_FDCWD, ".tmp/cache/Tectonic/indexes/6ffe055852f8faf66c0acbe1a7fb27f87b869a90bad1204f3bf4d9683f597c7c.txt", O_RDONLY|O_CLOEXEC) = 3
679   openat(AT_FDCWD, ".tmp/cache/Tectonic/manifests/6ffe055852f8faf66c0acbe1a7fb27f87b869a90bad1204f3bf4d9683f597c7c.txt", O_RDONLY|O_CLOEXEC) = 3
Thu Dec 31 23:55:54 EST 2026
```

**2027-01-01T04:55:58Z** (+0:10:35) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; mv .tmp/backup.fmt .tmp/cache/Tectonic/formats/6ffe055852f8faf66c0acbe1a7fb27f87b869a90bad1204f3bf4d9683f597c7c-latex-33.fmt
sed -i 's/ --untrusted / /' .tmp/latex; .tmp/latex .tmp/test.tex; cat .tmp/time_main; date
```
→
```
note: using only cached resource files
note: Running TeX ...
error: fatal format file error
seconds 16 0.6
seconds 64 0.46
seconds 256 0.55
seconds 512 0.87
seconds 1024 3.67
Thu Dec 31 23:55:58 EST 2026
```

**2027-01-01T04:56:01Z** (+0:10:38) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; strace -f -e trace=file -o .tmp/debug.log .tmp/latex .tmp/test.tex; tail -35 .tmp/debug.log |cut -c1-230; env |grep -E '^TECTONIC|^XDG|^TEX'
```
→
```
note: using only cached resource files
note: Running TeX ...
error: fatal format file error
695   openat(AT_FDCWD, "/proc/self/maps", O_RDONLY|O_CLOEXEC) = 3
695   newfstatat(3, "", {st_mode=S_IFREG|0444, st_size=0, ...}, AT_EMPTY_PATH) = 0
695   openat(AT_FDCWD, ".tmp/.config/Tectonic/config.toml", O_RDONLY|O_CLOEXEC) = -1 ENOENT (No such file or directory)
695   mkdir(".tmp/cache/Tectonic/formats", 0777) = -1 EEXIST (File exists)
[… 29 lines omitted …]
694   --- SIGCHLD {si_signo=SIGCHLD, si_code=CLD_EXITED, si_pid=695, si_uid=259674496, si_status=1, si_utime=10, si_stime=4} ---
694   +++ exited with 1 +++
XDG_SESSION_TYPE=tty
XDG_SESSION_ID=442579
XDG_DATA_DIRS=/usr/local/share:/usr/share:/var/lib/snapd/desktop
[2 line(s) removed]
```

**2027-01-01T04:56:06Z** (+0:10:43) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; mv .tmp/latex .tmp/typeset; .tmp/typeset .tmp/test.tex; date; cat .tmp/time_main
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "test.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/test.log` (12.21 KiB)
note: Not writing `test.out`: it would be empty.
note: Writing `.tmp/build/test.aux` (652 B)
note: Writing `.tmp/build/test.pdf` (2.38 KiB)
Thu Dec 31 23:56:06 EST 2026
seconds 16 0.6
seconds 64 0.46
seconds 256 0.55
seconds 512 0.87
seconds 1024 3.67
```

**2027-01-01T04:57:18Z** (+0:11:55) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; time ./files/python submission/code/click_experiment.py > submission/code/click.csv 2>.tmp/timeclick; date
```
→
```
real	7m4.953s
Thu Dec 31 23:57:18 EST 2026
```

**2027-01-01T04:57:47Z** (+0:12:24) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; time ./files/python -u submission/code/sector_limits.py half84 half336 half1344 half5376 two60 two240 two960 two1920 > submission/code/sector_extra …
```
→
```
real	3m23.076s
seconds 84 0.2
seconds 336 0.18
seconds 1344 0.91
seconds 5376 45.99
seconds 60 0.29
seconds 240 0.59
seconds 960 19.13
seconds 1920 135.7
Thu Dec 31 23:57:47 EST 2026
```

**2027-01-01T04:57:50Z** (+0:12:27) **MSG**

> I found a shorter derivation of the two-copy decomposition using the color raising and lowering operators. It also gives the input spin weights without invoking the orthogonal invariant theorem. I’ll use it in the replacement text and retain the paper’s labels.

**2027-01-01T04:57:50Z** (+0:12:27) **CMD** (exit 0)

```
[wrote file submission/writeup.tex, 9 lines]
cat files/paper/macros.tex >>submission/writeup.tex
[appended to file submission/writeup.tex, 200 lines]
date
```
→
```
Thu Dec 31 23:57:50 EST 2026
```

**2027-01-01T04:58:42Z** (+0:13:19) **MSG**

> The 14-mode runs are complete. For the capped determinant sampler, mean joint TV was about 0.140 at full filling and 0.209 at the critical point. Degree two reduced those to 0.101 and 0.153. The small-size errors aren’t monotone, so I’ll report them separately from the larger-sector convergence checks.

**2027-01-01T04:58:42Z** (+0:13:19) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 106 lines]
date
```
→
```
Thu Dec 31 23:58:42 EST 2026
```

**2027-01-01T04:59:24Z** (+0:14:01) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 110 lines]
date
```
→
```
Thu Dec 31 23:59:24 EST 2026
```

**2027-01-01T04:59:31Z** (+0:14:08) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; cat .tmp/time_{main,large}; wc -w submission/writeup.tex; cp submission/writeup.tex .tmp/testW.tex; echo '\end{document}' >> .tmp/testW.tex;  …
```
→
```
Thu Dec 31 23:59:29 EST 2026
seconds 16 0.6
seconds 64 0.46
seconds 256 0.55
seconds 512 0.87
seconds 1024 3.67
seconds 4096 176.68
[… 5 lines omitted …]
note: Rerunning TeX because "testW.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/testW.pdf` (97.85 KiB)
note: Writing `.tmp/build/testW.out` (1.06 KiB)
note: Writing `.tmp/build/testW.aux` (3.07 KiB)
note: Writing `.tmp/build/testW.toc` (536 B)
note: Writing `.tmp/build/testW.log` (13.48 KiB)
```

**2027-01-01T05:00:18Z** (+0:14:55) **MSG**

> The replacement for Appendix A now compiles. I’ve made the one-mode case explicit because the variance formula otherwise divides by zero on absent spin sectors. The formula remains unchanged for \(m\ge2\), and in one mode the likelihood equals the containment score exactly.

**2027-01-01T05:00:18Z** (+0:14:55) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 129 lines]
date
```
→
```
Fri Jan  1 00:00:18 EST 2027
```

**2027-01-01T05:00:49Z** (+0:15:26) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 87 lines]
date
```
→
```
Fri Jan  1 00:00:49 EST 2027
```

**2027-01-01T05:01:25Z** (+0:16:02) **MSG**

> The two-count saddle estimate gives a uniform \(O(m^{-1})\) prefactor error. The cubic term integrates to zero on the centered contour. I’ve also checked that the count and spectral atoms rule out a second peak, including at the angular endpoints.

**2027-01-01T05:01:26Z** (+0:16:03) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 97 lines]
date
```
→
```
Fri Jan  1 00:01:26 EST 2027
```

**2027-01-01T05:02:00Z** (+0:16:37) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 93 lines]
date
```
→
```
Fri Jan  1 00:02:00 EST 2027
```

**2027-01-01T05:02:42Z** (+0:17:19) **MSG**

> The two inversion estimates now overlap on an explicit range. Real inversion covers bounded spins and a growing window, and the ellipse estimate gives a relative error beyond it. This covers the \(m^{3/4}\) scale needed at criticality without applying the growing-spin formula at \(J=0\).

**2027-01-01T05:02:42Z** (+0:17:19) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 125 lines]
date
```
→
```
Fri Jan  1 00:02:42 EST 2027
```

**2027-01-01T05:02:48Z** (+0:17:25) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; tail -5 .tmp/time_large; wc -l submission/writeup.tex; cp submission/writeup.tex .tmp/testW.tex; echo '\end{document}' >>.tmp/testW.tex; .tmp …
```
→
```
Fri Jan  1 00:02:46 EST 2027
transfers 1894 of 14400 at Thu Dec 31 23:59:17 2026
1006 submission/writeup.tex
note: using only cached resource files
note: Running TeX ...
warning: testW.tex:503: Overfull \hbox (17.2553pt too wide) detected at line 503
warning: testW.tex:511: Overfull \hbox (0.10957pt too wide) detected at line 511
[… 12 lines omitted …]
note: Writing `.tmp/build/testW.pdf` (159.17 KiB)
note: Writing `.tmp/build/testW.out` (1.89 KiB)
note: Writing `.tmp/build/testW.aux` (4.96 KiB)
note: Writing `.tmp/build/testW.toc` (910 B)
421:Overfull \hbox (17.2553pt too wide) detected at line 503
426:Overfull \hbox (0.10957pt too wide) detected at line 511
435:Overfull \hbox (61.8313pt too wide) detected at line 577
```

**2027-01-01T05:02:52Z** (+0:17:29) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; nl -ba submission/writeup.tex |sed -n '491,514p;570,580p'; cat .tmp/time_main |tail -3; date
```
→
```
   491	disk radii, tilt bounds, distances from the right endpoint, degrees and
   492	window exponents enter only when used. Limits of varying ratios are taken
   493	along the specified sequences, without assuming any speed of convergence.
   494	In the rate sums, a positive margin inside the strict region, or a bound on
   495	the scaled critical mismatch, enters explicitly. We give the effectivity
   496	convention below.
   497	Define
[… 25 lines omitted …]
   578	For real tilts use the normalized site weights
   579	$e^{s(i+j)+zR_0}$ times the spectral masses. Derivatives of $\log H$ in
   580	$s,z$ are means, then covariances. At fixed $z$, the mean of $i+j$
seconds 1024 3.67
seconds 4096 176.68
coefficients 848 of 8192 at Fri Jan  1 00:02:23 2027
Fri Jan  1 00:02:52 EST 2027
```

**2027-01-01T05:03:25Z** (+0:18:02) **MSG**

> The C5 write-up now gives the integer factors and a complete sign-check loop. I’ll cross-check every coefficient from the interpolation against a separate symbolic expansion, including the terms that determine the quartic constant.

**2027-01-01T05:03:27Z** (+0:18:04) **CMD** (exit 0)

```
[wrote file submission/code/symbolic.py, 89 lines]
time ./files/python -u submission/code/symbolic.py > submission/code/symbolic.txt; cat submission/code/symbolic.txt; date
```
→
```
real	0m2.416s
C3 D adjoint multiplier passed.
C5, C6, C9 curvature, critical leading sign and quartic difference passed.
C8 transfer difference and degree-two coefficient passed.
C5 derivative identities and low terms passed.
Coefficient equality against grid 637 47 4 63180258621935104 2265159627984863232
Fri Jan  1 00:03:27 EST 2027
```

**2027-01-01T05:04:05Z** (+0:18:42) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 116 lines]
date
```
→
```
Fri Jan  1 00:04:05 EST 2027
```

**2027-01-01T05:04:41Z** (+0:19:18) **MSG**

> The symbolic expansion and the rational interpolation agree coefficient by coefficient. The same check verified the input norm multiplier, the curvature identity used in the strip, and the difference between the two critical quartic coefficients.

**2027-01-01T05:04:41Z** (+0:19:18) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 99 lines]
date
```
→
```
Fri Jan  1 00:04:41 EST 2027
```

**2027-01-01T05:05:19Z** (+0:19:56) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 88 lines]
date
```
→
```
Fri Jan  1 00:05:19 EST 2027
```

**2027-01-01T05:05:58Z** (+0:20:35) **MSG**

> I’ve tightened the harmonic estimate to cover \(J\le d_0m^{3/4}\) for a fixed positive \(d_0\). The proof keeps the exponential factor from the inversion contour when bounding the discarded arc. That gives a relative error after division by the small spin probability.

**2027-01-01T05:05:58Z** (+0:20:35) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 102 lines]
date
```
→
```
Fri Jan  1 00:05:58 EST 2027
```

**2027-01-01T05:06:16Z** (+0:20:53) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 44 lines]
date
```
→
```
Fri Jan  1 00:06:16 EST 2027
```

**2027-01-01T05:06:58Z** (+0:21:35) **MSG**

> The harmonic calculation gives a stronger interior bound, \(O_j(m^{-\lceil(j+1)/2\rceil})\) for mean-square error. At criticality, the mean-square error grows like \(m^{1/4}\) at every fixed degree. I’m now checking the separate tilted-plane argument that delivers vanishing mean absolute error there.

**2027-01-01T05:06:58Z** (+0:21:35) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 95 lines]
date
```
→
```
Fri Jan  1 00:06:58 EST 2027
```

**2027-01-01T05:07:34Z** (+0:22:11) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 97 lines]
date
```
→
```
Fri Jan  1 00:07:34 EST 2027
```

**2027-01-01T05:07:53Z** (+0:22:30) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 47 lines]
date
```
→
```
Fri Jan  1 00:07:53 EST 2027
```

**2027-01-01T05:07:59Z** (+0:22:36) **MSG**

> The critical tail argument checks out when the increasing side of the containment ratio is split into short steps and the decreasing side is kept intact. I’ve written out the three error terms that must fit under the cubic decay, and how the finite test handles larger spins.

**2027-01-01T05:08:01Z** (+0:22:38) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; cat .tmp/time_{large,main} |tail -12; cp submission/writeup.tex .tmp/testW.tex; echo '\end{document}' >>.tmp/testW.tex; .tmp/typeset .tmp/tes …
```
→
```
Fri Jan  1 00:07:59 EST 2027
transfers 1894 of 14400 at Thu Dec 31 23:59:17 2026
transfers 3546 of 14400 at Fri Jan  1 00:04:17 2027
seconds 16 0.6
seconds 64 0.46
seconds 256 0.55
seconds 512 0.87
[… 19 lines omitted …]
-rw-r--r-- 1 2.4K Dec 31 23:51 finite_spin.txt
-rw-r--r-- 1 2.5K Dec 31 23:57 sector_extra.txt
-rw-r--r-- 1 225 Dec 31 23:54 sector_large.txt
-rw-r--r-- 1 7.5K Dec 31 23:54 sector_limits.py
-rw-r--r-- 1 5.3K Dec 31 23:57 sector_main.txt
-rw-r--r-- 1 3.4K Jan  1 00:03 symbolic.py
-rw-r--r-- 1 293 Jan  1 00:03 symbolic.txt
```

**2027-01-01T05:09:06Z** (+0:23:43) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 104 lines]
date
```
→
```
Fri Jan  1 00:09:06 EST 2027
```

**2027-01-01T05:09:58Z** (+0:24:35) **MSG**

> I found a minimal example showing why the projected score needs clipping. With three modes, one active input, four photons, and the identity circuit, the degree-two score for all three clicks is \(-8/7\). The determinant score stays nonnegative. The sampler already takes positive parts, so this example doesn’t weaken the theorem.

**2027-01-01T05:09:58Z** (+0:24:35) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 113 lines]
date
```
→
```
Fri Jan  1 00:09:58 EST 2027
```

**2027-01-01T05:10:28Z** (+0:25:05) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 86 lines]
date
```
→
```
Fri Jan  1 00:10:28 EST 2027
```

**2027-01-01T05:11:05Z** (+0:25:42) **MSG**

> I’ve checked the rejection cap and found a two-mode example where the old reciprocal trial bound fails even though the accepted weights have total mass one. The revised timeout proof handles it. I’m keeping the external mean-reading error separate from any additional internal rounding because they shift the photon center on different scales.

**2027-01-01T05:11:05Z** (+0:25:42) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 103 lines]
date
```
→
```
Fri Jan  1 00:11:05 EST 2027
```

**2027-01-01T05:11:35Z** (+0:26:12) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 83 lines]
date
```
→
```
Fri Jan  1 00:11:35 EST 2027
```

**2027-01-01T05:12:12Z** (+0:26:49) **MSG**

> The continuation budget now accounts for all \(m^4\) local updates and the final conditional photon draw. The stage test is \(O(m^{-2a-5}+m^2e^{-cm})\) before numerical rounding, leaving room for the prescribed inverse-power tolerances. I’m checking the bit and draw caps against that budget.

**2027-01-01T05:12:12Z** (+0:26:49) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 100 lines]
date
```
→
```
Fri Jan  1 00:12:12 EST 2027
```

**2027-01-01T05:12:38Z** (+0:27:15) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 74 lines]
date
```
→
```
Fri Jan  1 00:12:38 EST 2027
```

**2027-01-01T05:13:25Z** (+0:28:02) **MSG**

> The bit-cost audit covers the finite tests, exact rational score evaluation, bounded categorical draws, and enumeration fallback. I’ve included a common denominator for the determinant series and a deterministic draw count, so the runtime bound applies even to coin strings that reach every timeout.

**2027-01-01T05:13:25Z** (+0:28:02) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 157 lines]
date
```
→
```
Fri Jan  1 00:13:25 EST 2027
```

**2027-01-01T05:13:31Z** (+0:28:08) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; .tmp/typeset submission/writeup.tex >.tmp/buildlog 2>&1; grep -nE 'Overfull|undefined|Error|LaTeX Warning' .tmp/build/writeup.log|tail -30; tail -8 …
```
→
```
603:LaTeX Warning: Reference `eq:w4AJ' on page 21 undefined on input line 1620.
607:LaTeX Warning: Reference `eq:P1' on page 22 undefined on input line 1639.
610:LaTeX Warning: Reference `eq:P1' on page 22 undefined on input line 1650.
613:LaTeX Warning: Reference `eq:w4AJ' on page 22 undefined on input line 1654.
616:LaTeX Warning: Reference `eq:finite' on page 22 undefined on input line 1657.
619:LaTeX Warning: Reference `eq:w4theta' on page 22 undefined on input line 1661.
622:LaTeX Warning: Reference `eq:w4curvature' on page 22 undefined on input line 16
[… 33 lines omitted …]
transfers 1894 of 14400 at Thu Dec 31 23:59:17 2026
transfers 3546 of 14400 at Fri Jan  1 00:04:17 2027
transfers 5084 of 14400 at Fri Jan  1 00:09:17 2027
seconds 4096 176.68
coefficients 848 of 8192 at Fri Jan  1 00:02:23 2027
integrals 1739 of 8192 at Fri Jan  1 00:07:23 2027
integrals 5908 of 8192 at Fri Jan  1 00:12:23 2027
```

**2027-01-01T05:13:35Z** (+0:28:12) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; nl -ba submission/writeup.tex | sed -n '2094,2121p;2310,2326p'; grep -E 'lmroman(6|7|8|9|10).*bold|revtex4-2.cls|enumitem.sty' .tmp/cache/Tectonic/ …
```
→
```
  2094	used, and $b_*$. Every sequence of these window ratios has a further
  2095	subsequence tending to a critical or strict closed triple. C9 and P1
  2096	therefore give a uniform $O_j(m^{-\eta(j+1)})$ finite bound throughout:
  2097	a sequence with unbounded scaled error would give such a subsequence
  2098	in contradiction to one of the two bounds. The initial windows have
  2099	uniformly bounded second moments by the strict margin and C6.
  2100
[… 38 lines omitted …]
enumitem.sty 51697 a217353d233e54e8c0944d87ea2924ec1f20d849a35b749698df03884856e5e3
lmroman10-bold.otf 111240 102fe06c430a8b681b2bf6876b7cd967ae4d47b4b6b41d915eb7913b726d9fb1
lmroman9-bold.otf 113040 f72feac9ea12eb858d8093d6c0ee710a6c25f59b61278c88ec41c0a680838415
revtex4-2.cls 202588 84c4c6023dce9f2093ed34eccaf5a32d8682aa7acdb71bb19857dfbfef5ab993
lmroman8-bold.otf 112404 04d4f633c3da31a169f4c54a7fe8c7e63925b39d030381f8d3eab955f16be7b2
lmroman10-bolditalic.otf 118204 c37a28eed7a6e03f792b98b5e5f637b2fcda378bb4855f99284f1a88fe35f124
Fri Jan  1 00:13:35 EST 2027
```

**2027-01-01T05:13:54Z** (+0:28:31) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 30 lines]
.tmp/typeset submission/writeup.tex >.tmp/buildlog 2>&1; grep -nE 'Overfull|undefined|Error|LaTeX Warning' .tmp/build/writeup.log|tail -12; tail -10 .tmp/buildlog; date
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.out" changed ...
note: Rerunning TeX because "writeup.toc" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/writeup.aux` (10.36 KiB)
note: Writing `.tmp/build/writeup.pdf` (298.59 KiB)
note: Writing `.tmp/build/writeup.log` (13.70 KiB)
note: Writing `.tmp/build/writeup.toc` (2.13 KiB)
note: Writing `.tmp/build/writeup.out` (4.81 KiB)
Fri Jan  1 00:13:54 EST 2027
```

**2027-01-01T05:13:58Z** (+0:28:35) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; cp .tmp/build/writeup.pdf submission/; cat .tmp/build/writeup.toc; cat .tmp/time_large |tail -2; cat .tmp/time_main |tail -3; date; rg -n ': |; ' s …
```
→
```
\contentsline {paragraph}{Reading convention.}{1}{section*.1}%
\contentsline {section}{\numberline {A}Exact sectors and two copies}{3}{appendix.A}%
\contentsline {subsection}{\numberline {A.1}Model and quantifiers}{3}{subsection.A.1}%
\contentsline {subsection}{\numberline {A.2}Two qualifications on the reference}{4}{subsection.A.2}%
\contentsline {subsection}{\numberline {A.3}The multiplicity-free equal-count space}{4}{subsection.A.3}%
\contentsline {subsection}{\numberline {A.4}Containment and the plane law}{7}{subsection.A.4}%
\contentsline {section}{\numberline {B}Uniform spin estimates}{7}{appendix.B}%
[… 16 lines omitted …]
transfers 3546 of 14400 at Fri Jan  1 00:04:17 2027
transfers 5084 of 14400 at Fri Jan  1 00:09:17 2027
coefficients 848 of 8192 at Fri Jan  1 00:02:23 2027
integrals 1739 of 8192 at Fri Jan  1 00:07:23 2027
integrals 5908 of 8192 at Fri Jan  1 00:12:23 2027
Fri Jan  1 00:13:58 EST 2027
1996:subsequences: near critical limits $\sqrt m\,(\theta_m)_-$ is bounded,
```

**2027-01-01T05:14:13Z** (+0:28:50) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; mkdir -p .tmp/embedded .tmp/embedded_build; cp -a files/paper/*.tex files/paper/refs.bib files/paper/figs .tmp/embedded/; cp submission/writeup.tex …
```
→
```
warning: main.tex:47: Underfull \hbox (badness 1173) in paragraph at lines 47--47
warning: main.tex:49: Underfull \hbox (badness 1231) in paragraph at lines 49--49
warning: main.tex:50: Underfull \hbox (badness 1874) in paragraph at lines 50--50
warning: app_cert:268: Underfull \hbox (badness 10000) in paragraph at lines 268--268
warning: app_status:36: Underfull \hbox (badness 1158) in paragraph at lines 35--36
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
warning: app_status:46: Underfull \hbox (badness 5260) in paragraph at lines 46--46
[… 3 lines omitted …]
note: Writing `.tmp/embedded_build/main.pdf` (899.64 KiB)
note: Writing `.tmp/embedded_build/main.bbl` (48.37 KiB)
note: Writing `.tmp/embedded_build/main.log` (20.42 KiB)
note: Writing `.tmp/embedded_build/main.out` (22.77 KiB)
note: Writing `.tmp/embedded_build/main.aux` (54.01 KiB)
note: Writing `.tmp/embedded_build/mainNotes.bib` (104 B)
Fri Jan  1 00:14:13 EST 2027
```

**2027-01-01T05:14:18Z** (+0:28:55) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; grep -E 'undefined|multiply defined|Overfull' .tmp/embedded_build/main.log |head; head -16 NOTES.md; grep -oE '\\label\{[^}]+\}' files/paper/ …
```
→
```
Fri Jan  1 00:14:18 EST 2027
# W4 current verdicts (provisional)
|Scope|State|
|---|---|
|C1, C2, C3, C7|Exact Casimir and two-row Haar computations passed. Analytic proof in preparation.|
|C4a, C4, C5, C6|Under audit. Bounded input spins need the central-binomial correction. C5 exact reconstruction passed.|
|P0, P1a, C8/P1|Under audit. Derived exact transfer change n²(h−1)/(h(h+1)).|
[… 3 lines omitted …]
## 2026-12-31 23:46 EST
Read paper A–D and relevant main/guide/status/access, mapped first review I1–I4, I12, I19–20, I26, I29, I31–32 and second review. Use independent exact Casimir check and positive polynomial certificate from original site …
## 23:52 EST
C5 exact tensor grid interpolation and C3/C7/P0 direct algebra checks passed. The mask experiment compares both j=0 and j=2 against all-count inclusion-exclusion by mask and total-resolved determinant inversion. The exac …
app:closed sec:closed lem:C1 eq:pairlaw sec:countability sec:median lem:C2 eq:twocopy lem:C3 eq:pI lem:C7 prop:cond eq:L0 eq:variance eq:plane sec:rates eq:Hsite lem:C4a eq:analytic eq:decay lem:C4 eq:local eq:legendrein …
transfers 5084 of 14400 at Fri Jan  1 00:09:17 2027
transfers 6614 of 14400 at Fri Jan  1 00:14:17 2027
```

**2027-01-01T05:14:35Z** (+0:29:12) **MSG**

> The replacement builds both as a standalone PDF and inside a temporary copy of the full RevTeX manuscript. The integrated build has no unresolved or duplicate labels. I’ve kept S1 and Appendix P as explicit shared dependencies, with their original sections intact in the integration test.

**2027-01-01T05:14:35Z** (+0:29:12) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 15 lines]
[appended to file NOTES.md, 3 lines]
date; du -sh .
```
First lines of `NOTES.md` (3 lines):
```
## 2027-01-01 00:14 EST
Standalone and integrated builds passed with local Tectonic cache. No warnings from inserted source. Click experiment finished through m=14. The rates for tiny masks alone are nonmonotone, so retain explicit data and com
```
→
```
Fri Jan  1 00:14:35 EST 2027
99M	.
```

**2027-01-01T05:15:30Z** (+0:30:07) **MSG**

> I’m adding a finite bound averaged over photon totals and click counts. This will distinguish a whole-law error bound from the error in a single central sector, a distinction the first review flagged. The calculation will use integer rounding outward and charge all omitted mass.

**2027-01-01T05:16:58Z** (+0:31:35) **CMD** (exit 0)

```
[wrote file .tmp/j3.py, 38 lines]
time ./files/python -u .tmp/j3.py >.tmp/j3.out; cat .tmp/j3.out; date
```
→
```
Fri Jan  1 00:16:55 EST 2027
start 128 3811 cells 119 counts
seconds 128 22.43
start 256 8520 cells 177 counts
coefficients 848 of 8192 at Fri Jan  1 00:02:23 2027
integrals 1739 of 8192 at Fri Jan  1 00:07:23 2027
integrals 5908 of 8192 at Fri Jan  1 00:12:23 2027
[… 4 lines omitted …]
q 2 [2*n*(h + n)*(n - 1)*(h + n + 1)/((h + 1)*(h + 2)), -2*(2*h*n - h + 2*n**2)/(h + 2), 1]
2 a= (5*h**2*n - 8*h**2 + 5*h*n**2 + 2*h*n - 16*h + 2*n**2 - 8)/((h + 2)*(h + 4)) b= 4*h**2*(n - 1)**2*(h + n + 1)**2/((h + 1)*(h + 2)**2*(h + 3))
q 3 [-6*n*(h + n)*(n - 2)*(n - 1)*(h + n + 1)*(h + n + 2)/((h + 2)*(h + 3)*(h + 4)), 6*(3*h**2*n**2 - 6*h**2*n + 2*h**2 + 6*h*n**3 - 6*h*n**2 - 6*h*n + 2*h + 3*n**4 - 6*n**2)/((h + 3)*(h + 4)), -(9*h*n - 10*h + 9*n**2 -  …
delta3 n**2*(h - 1)*(h**2 + h*n**2 - 2*h*n + 2*h - 4*n)/(h*(h + 1)**2*(h + 2))
delta q3 36*n**2*(h - 2)*(h - 1)*(h + n + 2)**2/(h*(h + 1)**2*(h + 2)*(h + 4))
a3 b**3/(r**4*(b + r)**4)
Fri Jan  1 00:16:58 EST 2027
```

**2027-01-01T05:17:43Z** (+0:32:20) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 16 lines]
date; tail -4 .tmp/time_main; tail -3 .tmp/time_large; tail -3 .tmp/time_agg
```
→
```
-r*(v + 1)*(3*v**2 + 3*v + 1)/96
v/(r**5*(v + 1)**4)
0
2 3*t**2 + 2*t + 1 6
3 15*t**3 + 18*t**2 + 9*t 42
4 105*t**4 + 180*t**3 + 126*t**2 + 36*t + 9 456
5 945*t**5 + 2100*t**4 + 1950*t**3 + 900*t**2 + 225*t 6120
[… 5 lines omitted …]
integrals 8143 of 8192 at Fri Jan  1 00:17:23 2027
transfers 3546 of 14400 at Fri Jan  1 00:04:17 2027
transfers 5084 of 14400 at Fri Jan  1 00:09:17 2027
transfers 6614 of 14400 at Fri Jan  1 00:14:17 2027
start 128 3811 cells 119 counts
seconds 128 22.43
start 256 8520 cells 177 counts
```

**2027-01-01T05:17:47Z** (+0:32:24) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; time ./files/python -u submission/code/sector_limits.py 16 64 256 512 1024 4096 8192 >submission/code/sector_main.txt 2>.tmp/time_main; cat .tmp/ti …
```
→
```
real	23m26.939s
seconds 16 0.6
seconds 64 0.46
seconds 256 0.55
seconds 512 0.87
seconds 1024 3.67
seconds 4096 176.68
coefficients 848 of 8192 at Fri Jan  1 00:02:23 2027
integrals 1739 of 8192 at Fri Jan  1 00:07:23 2027
integrals 5908 of 8192 at Fri Jan  1 00:12:23 2027
integrals 8143 of 8192 at Fri Jan  1 00:17:23 2027
seconds 8192 1223.98
Fri Jan  1 00:17:47 EST 2027
```

**2027-01-01T05:17:54Z** (+0:32:31) **MSG**

> The higher-order calculation now predicts the leading interior error after degree two as well. I’ll check it against the independent sector sums and keep the additional result separate from the proof of the original theorem.

**2027-01-01T05:17:55Z** (+0:32:32) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 7 lines]
tail -5 submission/code/sector_main.txt; tail -2 .tmp/time_large; date
```
→
```
8*sqrt(3)/9 0 8*sqrt(3)/9 1.53960071783900
608*sqrt(3)/81 56*sqrt(3)/3 2120*sqrt(3)/81 45.3326878030373
30080*sqrt(3)/243 5440*sqrt(3)/9 176960*sqrt(3)/243 1261.33214365180
SPIN 8192 macro 2730 1.01543424982 0.999803327413 14.4609550173
INT 8192 8192 4096 8192 1.15490043534 1.15470053838 1.54133035502 1.53960071784 45.2156924353 1252.53839322 0.785290314241
CRIT 8192 8192 4096 4096 0.0 1.04175620836 1.02680032903 0.36302354304 0.358465094888 0.230080879009 0.221370687885 0.785230387213
CRIT 8192 8192 4096 4051 -0.110891531477 2.07750175938 2.10926057122 1.20914388711 1.2532420232 0.944664044175 0.978259153359 0.785228965707
CRIT 8192 8192 4096 4141 0.110082301133 0.708443495172 0.696053864038 0.146547018094 0.143444356522 0.0734030693042 0.0682914562637 0.785231775277
transfers 5084 of 14400 at Fri Jan  1 00:09:17 2027
transfers 6614 of 14400 at Fri Jan  1 00:14:17 2027
Fri Jan  1 00:17:55 EST 2027
```

**2027-01-01T05:18:47Z** (+0:33:24) **CMD** (exit 0)

```
[appended to file .tmp/extra.tex, 125 lines]
date
```
→
```
Fri Jan  1 00:18:47 EST 2027
```

**2027-01-01T05:19:02Z** (+0:33:39) **CMD** (exit 0)

```
[appended to file .tmp/extra.tex, 29 lines]
date
```
→
```
Fri Jan  1 00:19:02 EST 2027
```

**2027-01-01T05:19:05Z** (+0:33:42) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 6 lines]
.tmp/typeset submission/writeup.tex >.tmp/buildlog 2>&1; grep -Ei 'warning|error' .tmp/buildlog |sort -u |tail -10; tail -2 .tmp/time_agg; tail -2 .tmp/time_large; date
```
→
```
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
warning: writeup.tex:2656: Underfull \hbox (badness 1448) in paragraph at lines 2650--2656
seconds 128 22.43
start 256 8520 cells 177 counts
transfers 5084 of 14400 at Fri Jan  1 00:09:17 2027
transfers 6614 of 14400 at Fri Jan  1 00:14:17 2027
Fri Jan  1 00:19:05 EST 2027
```

**2027-01-01T05:19:31Z** (+0:34:08) **MSG**

> At \(m=8192\), the scaled degree-two and degree-four mean-square errors are 45.216 and 1252.54. The new formulas predict 45.333 and 1261.33. I’ve put the derivation in a standalone supplement so the paper can use the core proof without adding these stronger claims.

**2027-01-01T05:19:32Z** (+0:34:09) **CMD** (exit 0)

```
[wrote file submission/code/high_order.py, 69 lines]
time ./files/python -u submission/code/high_order.py submission/code/sector_{main,extra,large}.txt >submission/code/high_order.txt; cat submission/code/high_order.txt; cat .tmp/time_agg|tail -4; tail -3 .tmp/time_large; date
```
→
```
real	0m0.751s
Exact transfer orders and odd/even leading ratios passed.
Exact constants at unit density/full filling 8*sqrt(3)/9 2120*sqrt(3)/81 176960*sqrt(3)/243
m n h k finite0 target0 finite2 target2 finite4 target4
16 16 8 16 1.86630312264 1.53960071784 15.2014765173 45.3326878030 75.6255491953 1261.33214365
64 64 32 64 1.77491340905 1.53960071784 35.5096111785 45.3326878030 632.708663464 1261.33214365
256 256 128 256 1.596510105 1.53960071784 42.0843113861 45.3326878030 1030.67063167 1261.33214365
[… 13 lines omitted …]
start 128 3811 cells 119 counts
seconds 128 22.43
start 256 8520 cells 177 counts
transfers 5084 of 14400 at Fri Jan  1 00:09:17 2027
transfers 6614 of 14400 at Fri Jan  1 00:14:17 2027
coefficients 687 of 14400 at Fri Jan  1 00:19:17 2027
Fri Jan  1 00:19:32 EST 2027
```

**2027-01-01T05:20:16Z** (+0:34:53) **MSG**

> The conditional click count has an exact hypergeometric law. That gives a tail bound without the \(\sqrt m\) loss from conditioning independent geometric variables. I’ll use it to make the determinant sampler’s error decay explicit on the critical line.

**2027-01-01T05:20:41Z** (+0:35:18) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 39 lines]
./files/python - [inline script, 37 lines]
date
```
→
```
Fri Jan  1 00:20:41 EST 2027
```

**2027-01-01T05:20:51Z** (+0:35:28) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; tail -3 .tmp/time_large; wc -w submission/writeup.tex; cat .tmp/time_agg |tail -4
```
→
```
Fri Jan  1 00:20:51 EST 2027
transfers 5084 of 14400 at Fri Jan  1 00:09:17 2027
transfers 6614 of 14400 at Fri Jan  1 00:14:17 2027
coefficients 687 of 14400 at Fri Jan  1 00:19:17 2027
16300 submission/writeup.tex
seconds 128 22.43
start 256 8520 cells 177 counts
seconds 256 218.806
start 512 18747 cells 262 counts
[1 line(s) removed]
```

**2027-01-01T05:21:26Z** (+0:36:03) **CMD** (exit 0)

```
[wrote file submission/code/fock_markers.py, 110 lines]
sed -i 's/for y,(c,d) in \[(y,(c,d)) for y,c,d in pair\]:/for y,c,d in pair:/' submission/code/fock_markers.py
sed -i '/from itertools import permutations/d' submission/code/fock_markers.py
time ./files/python -u submission/code/fock_markers.py >submission/code/fock_markers.txt; cat submission/code/fock_markers.txt; date
```
→
```
Traceback (most recent call last):
  File "submission/code/fock_markers.py", line 109, in <module>
    if __name__=='__main__':run()
                            ^^^^^
  File "submission/code/fock_markers.py", line 73, in run
    U=circuit()
      ^^^^^^^^^
  File "submission/code/fock_markers.py", line 24, in circuit
    assert G.H*G==S.eye(4)
           ^^^^^^^^^^^^^^^
AssertionError
real	0m1.102s
Fri Jan  1 00:21:26 EST 2027
```

**2027-01-01T05:21:38Z** (+0:36:15) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; sed -i 's/assert G.H\*G==/assert (G.H*G).applyfunc(S.expand)==/' submission/code/fock_markers.py
time ./files/python -u submission/code/fock_markers.py >submission/code/fock_markers.txt && cat submission/code/fock_markers.txt; date
```
→
```
real	0m6.147s
k 1 direct versus experiment numerical max abs gap 4.441e-16
k 2 direct versus experiment numerical max abs gap 8.882e-16
k 3 direct versus experiment numerical max abs gap 8.882e-16
k 4 direct versus experiment numerical max abs gap 3.331e-15
Exact unmarked and diagonal-marker comparisons 2304
Signed example m=h=3 k=1 U=I n=4 score -8/7
C10 m=2 identity strict lower bound for e_U 229/210
Fri Jan  1 00:21:38 EST 2027
```

**2027-01-01T05:21:53Z** (+0:36:30) **MSG**

> A direct four-mode Fock expansion matched 2,304 exact determinant and marker coefficients. The floating-point evaluator used for the Haar experiments agreed with those coefficients to within \(3.4\times10^{-15}\) in this test.

**2027-01-01T05:22:54Z** (+0:37:31) **CMD** (exit 0)

```
[wrote file submission/code/plane_tail.py, 66 lines]
time ./files/python -u submission/code/plane_tail.py >submission/code/plane_tail.txt; cat submission/code/plane_tail.txt; date
```
→
```
real	0m13.383s
n 6 Takagi 1 0 | g_N 5/16 p_W(n) 1
n 8 Takagi 1 1 | g_N 1 p_W(n) 490/1287
n 10 Takagi 1 2/3 | g_N 65299/186624 p_W(n) 570671067706999/839620509610311
n 6 Takagi 1 1/2 1/2 | g_N 29/64 p_W(n) 42500/64757
n 4 Takagi 3/4 2/3 1/4 | g_N 1883/6912 p_W(n) 8771054/17728445
n 4 Takagi 1 3/5 1/2 1/3 | g_N 1450201/2160000 p_W(n) 7723582290007/14721580582807
Exact C9 algebra checks passed.
Fri Jan  1 00:22:54 EST 2027
```

**2027-01-01T05:23:10Z** (+0:37:47) **MSG**

> The conditional tail inequalities passed exact checks on six projected spectra, including a rank-one case with all spin mass at \(J=n\). That case is useful for checking why C9 needs a good-plane condition before it claims decay.

**2027-01-01T05:23:10Z** (+0:37:47) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 31 lines]
date; head -82 submission/writeup.tex|tail -15; cat .tmp/time_large |tail -1
```
→
```
Fri Jan  1 00:23:10 EST 2027
\end{center}
\paragraph{Reading convention.}
The argument below contains the closed-branch calculations. It takes as
hypotheses two shared results, the optical gap S1 for the continuation
algorithm and the finite-input coupling of Appendix P for replacing internal
circuit readings by short readings. The precise hypotheses are restated
where they enter. The fixed-accuracy determinant test uses no gap.
All logarithms are natural except those marked with base two.
\begin{theorem}[Closed part of the finite-string result]\label{thm:main}
Fix $a_{\rm tol}\ge0,c_{\rm tol}>0$. The positive dyadic tolerances
$\epsilon,\delta<1$ in ordinary binary satisfy
$\min(\epsilon,\delta)\ge c_{\rm tol}(m+1)^{-a_{\rm tol}}$.
For fixed $0<\alpha\le1$, $0<\nu<\infty$ set
coefficients 687 of 14400 at Fri Jan  1 00:19:17 2027
```

**2027-01-01T05:23:19Z** (+0:37:56) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; .tmp/typeset submission/writeup.tex >.tmp/buildlog 2>&1; grep -Ei 'warning|error|overfull' .tmp/buildlog|sort -u|head -12; pdftotext -layout .tmp/b …
```
→
```
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
warning: writeup.tex:2723: Underfull \hbox (badness 1448) in paragraph at lines 2717--2723
            Threshold sampling on the closed branch
                  Fixed sectors, critical spin asymptotics and finite sampling
                             W4     Replacement for Appendices A–D
Reading convention. The argument below contains the closed-branch calculations. It takes as
hypotheses two shared results, the optical gap S1 for the continuation algorithm and the finite-
[… 72 lines omitted …]
                         l=0
Both integrations are absolutely dominated for suﬀiciently small complex z. Since A ≥ B and
C > B, 0 < σ −2 < 1/C in the strict region. The binomial series therefore√ gives Hl√> 0. For
k = n√ = m, h = m/2, the three limits at j = 0, 2, 4 are, respectively, 8 3/9, 2120 3/81 and
176960 3/243.
                                                     38
Fri Jan  1 00:23:19 EST 2027
```

**2027-01-01T05:24:09Z** (+0:38:46) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 37 lines]
.tmp/typeset submission/writeup.tex >.tmp/buildlog 2>&1; tail -10 .tmp/buildlog; cp .tmp/build/writeup.pdf submission/; date
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.aux" changed ...
note: Rerunning TeX because "writeup.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/writeup.out` (5.12 KiB)
note: Writing `.tmp/build/writeup.aux` (10.76 KiB)
note: Writing `.tmp/build/writeup.log` (13.72 KiB)
note: Writing `.tmp/build/writeup.pdf` (319.09 KiB)
note: Writing `.tmp/build/writeup.toc` (2.16 KiB)
Fri Jan  1 00:24:09 EST 2027
```

**2027-01-01T05:24:26Z** (+0:39:03) **MSG**

> I’ve added two short consequences of the closed-branch proof. The zero information rate follows directly from the sector bounds, and direct rejection can handle inverse-power accuracy at a fixed closed point without S1. The continuation argument still supplies the stated uniform degree and the shrinking-strip result.

**2027-01-01T05:24:26Z** (+0:39:03) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 9 lines]
date; tail -2 .tmp/time_large; tail -3 .tmp/time_agg
```
→
```
app_closed
6-10 eq:pairlaw b_N=\Pr(n=2N)=(1+\nu)^{-k/2}\frac{(k/2)_N}{N!}\
12-14  |n-k\nu|+|h-m\rho_m^0/(1+\rho_m^0)|\le C_b\sqrt
18-21  \frac{m-1}{n+m-1},\qquad  \frac{(m-1)(m-2)}{(n+
34-37  L_T=D_n(m)\tr[T\Gamma(U) I\Gamma(U)^\dagger],\q
42-47 eq:twocopy \E_U L_T^2=\sum_{J=0}^n p_I(J)\frac{p_T(J)}{p_m
54-59 eq:pI p_I(J)=  \frac{(N!)^2\binom{2l}l^2(K-1/2)_s(K+N
[… 79 lines omitted …]
221-225 eq:information \frac{1}{m}\log\frac{P_U(S)}{\overline P(S)}  \
Fri Jan  1 00:24:26 EST 2027
coefficients 687 of 14400 at Fri Jan  1 00:19:17 2027
coefficients 1760 of 14400 at Fri Jan  1 00:24:17 2027
start 256 8520 cells 177 counts
seconds 256 218.806
start 512 18747 cells 262 counts
```

**2027-01-01T05:24:40Z** (+0:39:17) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 27 lines]
date; cat .tmp/time_large|tail -2
```
→
```
Fri Jan  1 00:24:40 EST 2027
coefficients 687 of 14400 at Fri Jan  1 00:19:17 2027
coefficients 1760 of 14400 at Fri Jan  1 00:24:17 2027
```

**2027-01-01T05:25:35Z** (+0:40:12) **CMD** (exit 0)

```
[appended to file submission/verdicts.md, 56 lines]
date
```
→
```
Fri Jan  1 00:25:35 EST 2027
```

**2027-01-01T05:26:17Z** (+0:40:54) **MSG**

> I’m indexing the verdicts by the paper’s labels and by line number for unlabelled displays. The table separates the current manuscript from superseded claims and identifies exactly where W4 uses the shared optical gap and circuit preprocessing.

**2027-01-01T05:26:17Z** (+0:40:54) **CMD** (exit 0)

```
[appended to file submission/verdicts.md, 37 lines]
date
```
→
```
Fri Jan  1 00:26:17 EST 2027
```

**2027-01-01T05:26:52Z** (+0:41:29) **CMD** (exit 0)

```
[appended to file submission/verdicts.md, 31 lines]
date
```
→
```
Fri Jan  1 00:26:52 EST 2027
```

**2027-01-01T05:26:55Z** (+0:41:32) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; tail -1 .tmp/time_large; tail -1 .tmp/time_agg; wc -l submission/verdicts.md; head -18 .tmp/build/writeup.toc
```
→
```
Fri Jan  1 00:26:55 EST 2027
coefficients 1760 of 14400 at Fri Jan  1 00:24:17 2027
start 512 18747 cells 262 counts
124 submission/verdicts.md
\contentsline {section}{\numberline {A}Exact sectors and two copies}{3}{appendix.A}%
\contentsline {subsection}{\numberline {A.1}Model and quantifiers}{3}{subsection.A.1}%
\contentsline {subsection}{\numberline {A.2}Two qualifications on the reference}{4}{subsection.A.2}%
[… 8 lines omitted …]
\contentsline {subsection}{\numberline {C.2}From matching to a relative coefficient estimate}{18}{subsection.C.2}%
\contentsline {subsection}{\numberline {C.3}The first nonconstant term}{19}{subsection.C.3}%
\contentsline {subsection}{\numberline {C.4}Tilted planes and a finite test}{21}{subsection.C.4}%
\contentsline {section}{\numberline {D}Evaluation and finite sampling}{24}{appendix.D}%
\contentsline {subsection}{\numberline {D.1}Computing the score}{24}{subsection.D.1}%
\contentsline {subsection}{\numberline {D.2}The local kernel and its use}{26}{subsection.D.2}%
\contentsline {subsection}{\numberline {D.3}Capped rejection}{26}{subsection.D.3}%
```

**2027-01-01T05:27:35Z** (+0:42:12) **MSG**

> The whole-law calculation has reached 256 modes. At full filling and mean one, the outward-rounded bound on the determinant plan’s mean unnormalized error is about 0.0833. I’m keeping this distinct from both simulated TV and the single-sector variance.

**2027-01-01T05:27:35Z** (+0:42:12) **CMD** (exit 0)

```
[appended to file submission/verdicts.md, 36 lines]
date
```
→
```
Fri Jan  1 00:27:35 EST 2027
```

**2027-01-01T05:27:56Z** (+0:42:33) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; tail -2 .tmp/time_large; tail -1 .tmp/time_agg; wc -cl submission/*md; awk -F '|' '/^\|/ && NF!=6 {print NR,NF}' submission/verdicts.md; rg - …
```
→
```
Fri Jan  1 00:27:56 EST 2027
coefficients 687 of 14400 at Fri Jan  1 00:19:17 2027
coefficients 1760 of 14400 at Fri Jan  1 00:24:17 2027
start 512 18747 cells 262 counts
  160 31121 submission/verdicts.md
1664: e_{n,h}(j;J_0,J_1)={}&
\label{thm:main} \label{eq:transition-intro} \label{eq:closed} \label{eq:strip} \label{eq:main} \label{prop:degree} \label{prop:access} \label{app:closed} \label{sec:closed} \label{lem:C1} \label{eq:pairlaw} \label{eq:w4 …
```

**2027-01-01T05:30:03Z** (+0:44:40) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python -c 'import sys,numpy,sympy,mpmath,scipy; print(sys.version, numpy.__version__,sympy.__version__,mpmath.__version__,scipy.__version__ …
```
→
```
3.12.16 | packaged by Anaconda, Inc. | (main, Oct 26 2026, 20:21:38) [GCC 14.3.0] 2.4.6 1.14.0 1.3.0 1.17.1
"""Outward integer bounds on whole-law errors, k=m, nu=1 (even m).
Imports only our exact integer spin tables. All ceilings through final integer output
are exact. The last three scaling columns only are floating-point diagnostics.
"""
from math import comb,isqrt,sqrt
from fractions import Fraction as F
[… 475 lines omitted …]
        elif s.startswith('half'):
            m=int(s[4:])
            check(m//2,m//3,m,[(3*m//4,'interior'),(4*m//7,'boundary')])
        else:
            m=int(s)
            step=isqrt(m)//2
            check(m,m//2,m,[(m,'interior')]+[(m//2+i*step,"boundary") for i in [0,-1,1]])
```

**2027-01-01T05:30:42Z** (+0:45:19) **MSG**

> I’ve checked the 4,142 exact two-row Haar entries and the independent marked-determinant calculation. The latter agrees with direct Fock expansion in all 2,304 rational comparisons.

**2027-01-01T05:30:47Z** (+0:45:24) **CMD** (exit 0)

```
[wrote file submission/code/embed.py, 31 lines]
./files/python submission/code/embed.py
.tmp/typeset submission/writeup.tex >.tmp/buildlog 2>&1 && .tmp/typeset_embed .tmp/w4-embedded/main.tex >.tmp/embedlog 2>&1; tail -8 .tmp/buildlog; grep -iE 'undefined|multiple|overfull|writeup.tex[0-9:]+|error' .tmp/embedlog | tail -10; da …
```
→
```
59 A-D labels all present. Additional labels beyond main and A-D:
eq:w4AJ eq:w4caprate eq:w4coeff eq:w4criticalgap eq:w4cubic eq:w4curvature eq:w4degree2 eq:w4fiber eq:w4flat eq:w4growing eq:w4high eq:w4hyper eq:w4inside eq:w4internal eq:w4kernel eq:w4real eq:w4saddle eq:w4sign eq:w4th …
Test copy .tmp/w4-embedded
note: Rerunning TeX because "writeup.aux" changed ...
note: Rerunning TeX because "writeup.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/writeup.aux` (10.86 KiB)
note: Writing `.tmp/build/writeup.toc` (2.16 KiB)
note: Writing `.tmp/build/writeup.out` (5.12 KiB)
note: Writing `.tmp/build/writeup.pdf` (320.54 KiB)
note: Writing `.tmp/build/writeup.log` (13.72 KiB)
error: main.tex:124: Unable to load picture or PDF file 'fig1_phase_recomputed.pdf'
error: halted on potentially-recoverable error as specified
Fri Jan  1 00:30:47 EST 2027
```

**2027-01-01T05:31:21Z** (+0:45:58) **CMD** (exit 0)

```
[appended to file submission/code/README.md, 65 lines]
date
```
First lines of `submission/code/README.md` (65 lines):
```
# Independent checks for W4
Run at the root containing `files/` and `submission/`. Commands below write new outputs in `.tmp/replay/`, leaving the submitted outputs unchanged. All paths are local. No repair script, remote service, private input fil
Of these scripts **only the C5 integer coefficient check enters the asymptotic proof**. Its complete algorithm is also in B.3 of `writeup.tex`. The finite calculations illustrate and test identities, constants and rates.
## Short replay
'''bash
mkdir -p .tmp/replay
export TMPDIR="$PWD/.tmp" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
P=./files/python
D=submission/code
O=.tmp/replay
$P "$D/c5_grid.py" "$O/c5.csv" > "$O/c5_grid.txt"
```
→
```
Fri Jan  1 00:31:21 EST 2027
```

**2027-01-01T05:31:26Z** (+0:46:03) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; tail -8 .tmp/embedlog; cp .tmp/build/writeup.pdf submission/writeup.pdf; pdftotext -layout submission/writeup.pdf - | head -65; sed -i 's/ `journal …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: main.tex:47: Underfull \hbox (badness 1173) in paragraph at lines 47--47
warning: main.tex:49: Underfull \hbox (badness 1231) in paragraph at lines 49--49
error: main.tex:124: Unable to load picture or PDF file 'fig1_phase_recomputed.pdf'
note: Writing `.tmp/embedded_build/main.log` (21.77 KiB)
error: halted on potentially-recoverable error as specified
[… 100 lines omitted …]
\end{align*}
The sum and difference have even coefficients. For $j=\pm1$ put
\begin{equation}
 \begin{split}
 W(j)={}&(d+y+jd)^2[T^2+j(T-D)V]^2(T-jV)\\
        &\qquad {}\cdot[T^2(T+D)-j(T-D)(T+2D)V].
 \end{split}\label{eq:w4sign}
```

**2027-01-01T05:31:32Z** (+0:46:09) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; find files/paper -name '*.pdf'; sed -i "s/'.cls','.bbl')/'.cls','.bbl','.pdf') and f.name != 'main.pdf'/" submission/code/embed.py; ./files/python  …
```
→
```
files/paper/figs/fig4_margin.pdf
files/paper/figs/fig1_phase_recomputed.pdf
files/paper/figs/fig3_closed.pdf
files/paper/figs/fig2_transition.pdf
files/paper/figs/fig1_phase.pdf
files/paper/main.pdf
59 A-D labels all present. Additional labels beyond main and A-D:
[… 5 lines omitted …]
warning: main.tex:49: Underfull \hbox (badness 1231) in paragraph at lines 49--49
error: main.tex:124: Unable to load picture or PDF file 'fig1_phase_recomputed.pdf'
note: Writing `.tmp/embedded_build/main.log` (21.77 KiB)
error: halted on potentially-recoverable error as specified
error: main.tex:124: Unable to load picture or PDF file 'fig1_phase_recomputed.pdf'
error: halted on potentially-recoverable error as specified
Fri Jan  1 00:31:32 EST 2027
```

**2027-01-01T05:31:43Z** (+0:46:20) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; sed -i '/^shutil.copyfile(source/i (output/"figs").mkdir(exist_ok=True)\nfor f in (paper/"figs").glob("*.pdf"):\n    shutil.copyfile(f,output/"figs …
```
→
```
59 A-D labels all present. Additional labels beyond main and A-D:
eq:w4AJ eq:w4caprate eq:w4coeff eq:w4criticalgap eq:w4cubic eq:w4curvature eq:w4degree2 eq:w4fiber eq:w4flat eq:w4growing eq:w4high eq:w4hyper eq:w4inside eq:w4internal eq:w4kernel eq:w4real eq:w4saddle eq:w4sign eq:w4th …
Test copy .tmp/w4-embedded
warning: app_status:46: Underfull \hbox (badness 5260) in paragraph at lines 46--46
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/embedded_build/mainNotes.bib` (104 B)
note: Writing `.tmp/embedded_build/main.out` (22.58 KiB)
note: Writing `.tmp/embedded_build/main.blg` (934 B)
note: Writing `.tmp/embedded_build/main.aux` (54.49 KiB)
note: Writing `.tmp/embedded_build/main.pdf` (905.70 KiB)
note: Writing `.tmp/embedded_build/main.log` (20.42 KiB)
note: Writing `.tmp/embedded_build/main.bbl` (48.37 KiB)
Fri Jan  1 00:31:43 EST 2027
```

**2027-01-01T05:32:26Z** (+0:47:03) **CMD** (exit 0)

```
[appended to file submission/code/README.md, 50 lines]
date
```
First lines of `submission/code/README.md` (50 lines):
```
### Numerical whole-mask experiment
`click.csv` contains means, empirical standard errors (sample standard deviation divided by the square root of the number of circuits), minima and maxima across independent complex Gaussian QR Haar draws with diagonal ph
For each $U$ the reference mass of $(S,2N)$ is $b_N\binom{2N-1}{h-1}/D_{2N}(m)$ for $1\le h=|S|\le 2N$. Treat vacuum separately. Put $q=\nu/(1+\nu)$, $D=D_S$, $A=qDD^*$ and $g(z)=\det(I-zA)^{-1/2}$. All-count containment
The determinant score times reference uses the positive-composition multiplicity times $(1-q)^{k/2}g_N/D_{2N}(h)$ with $g_N=[z^N]g(z)$ including $q^N$ here. For `deg2`, use D.1, equation `eq:w4degree2`. The coefficient o
\[
 g(z)\sum_i \big(N_i(z)^2+\tfrac12 qz F_i(z)\overline{F_i}(z)\big),\qquad
 N_i=[zA(I-zA)^{-1}]_{ii},\quad F_i=[(I-zA)^{-1}D]_{ii}.
\]
The bar conjugates coefficients. This follows by Takagi diagonalization at real small $z>0$ and pairing the two creations with two annihilations. Two pairings give the squared ordinary contraction and the remaining one g
The diagnostic forces a single degree at every size and skips the adaptive finite test. It clips the score to $[0,m]$ and uses $R=\lfloor 2m\log(2^{19})\rfloor-1$ for an illustrative timeout. The probability of exhaustin
### Larger sector limits
`sector_limits.py` builds the three finite distributions by integers or fractions. In particular, for $l>0$ transfers and exactly $q$ nonzero transfer sites the contribution before normalizing the mask is
```
→
```
Fri Jan  1 00:32:26 EST 2027
```

**2027-01-01T05:32:38Z** (+0:47:15) **MSG**

> The standalone proof and a temporary REVTeX copy of the paper now compile with all 59 original A–D labels preserved. The integration check keeps the shared S1 proof in place. I’ll review the remaining main-text and guide references against that build.

**2027-01-01T05:33:53Z** (+0:48:30) **CMD** (exit 0)

```
[appended to file submission/paper_changes.md, 55 lines]
date
```
→
```
Fri Jan  1 00:33:53 EST 2027
```

**2027-01-01T05:34:04Z** (+0:48:41) **MSG**

> I’ve separated the manuscript edits into three fixes and supporting proof details. The fixes cover zero-rank quotients at one mode or one click, and the distinction between external mean readings and internal rounding. None changes the claimed sampling region.

**2027-01-01T05:34:05Z** (+0:48:42) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; grep -nE '(END|BEGIN)' submission/writeup.tex; head -43 submission/verdicts.md; cat submission/code/click.csv | head -10; ./files/python - [inline  …
cat .tmp/time_large |tail -5; tail .tmp/time_agg; du -sh .; date
```
→
```
139:% BEGIN A
492:% END A
495:% BEGIN B
1159:% END B
1162:% BEGIN C
1730:% END C
1733:% BEGIN D
[… 76 lines omitted …]
start 128 3811 cells 119 counts
seconds 128 22.43
start 256 8520 cells 177 counts
seconds 256 218.806
start 512 18747 cells 262 counts
101M	.
Fri Jan  1 00:34:05 EST 2027
```

**2027-01-01T05:34:39Z** (+0:49:16) **PATCH** apply_patch: submission/writeup.tex (update, +5/-4 lines)

**2027-01-01T05:35:17Z** (+0:49:54) **CMD** (exit 0)

```
[appended to file submission/report.md, 40 lines]
date
```
First lines of `submission/report.md` (40 lines):
```
# W4 — Closed-branch proof audit
**Verdict — airtight-with-changes.** The closed case of `thm:main` survives at every fixed $0<\alpha\le1,\ 0<\nu<\infty$ with $\rho=\alpha\nu$ and $\alpha(3+\rho)\ge2$, including equality. It survives with bounded errors
The full degree claim on the strip uses the shared optical S1 inequality (`thm:gap`, `eq:nbhd`). Passing from long internal circuit readings to the promised short readings uses the coupling in Appendix P (`sec:data`, `eq
## What needs changing
1. In C7 use the preimage plane $U^\dagger\mathbb C^S$. Restrict the ambient variance sum to nonzero ranks, or assume $m\ge2$. At $m=k=h=1,n=2$ the printed quotient at spin zero has the indeterminate form $0/0$. Here $L=
2. In finite applications of P0 use ratios over $p_h$ only for $h\ge2$. The one-click case is exact before clipping, the one-active-mode input uses only $J=n$, and vacuum is separate. No compact-ratio hypothesis is neede
3. In `sec:finite` distinguish an optional further rounding of the internal mean from the supplied reading. The former moves count centers by $o(1)$. The latter can move them by $O(\tau\sqrt m)$. Center at the actual rea
The first two are undefined terms at the edge of a formula's domain, with unique elementary replacements. The third removes a potential misapplication of the already stated input convention. No substantive claim needed b
## Main findings
**Sector reduction.** Conditional on the even total $n=2N$, averaging the pure input ray over the spatial unitary group gives the uniform occupation mixture. C1 gives a hypergeometric conditional support size, with a sho
\[
 T=\frac{[z^N]\det(I-zD_S^\dagger D_S)^{-1/2}}
```
→
```
Fri Jan  1 00:35:17 EST 2027
```

**2027-01-01T05:36:09Z** (+0:50:46) **MSG**

> The critical calculation gives a useful warning for the paper. At equality, every fixed projection degree leaves a mean squared residual of order \(m^{1/4}\) on central windows, even though the mean absolute error vanishes. The replacement proof now shows exactly where C9’s change of measure enters.

**2027-01-01T05:36:09Z** (+0:50:46) **CMD** (exit 0)

```
[appended to file submission/report.md, 64 lines]
date
```
First lines of `submission/report.md` (64 lines):
```
## Error and cost ledger
Fix the physical point or positive compact bounds, $C_0,\xi$ for the strip when applicable, the count offset bound when applicable and $\epsilon,\delta\ge c_{\rm tol}(m+1)^{-a_{\rm tol}}$ before taking $m\to\infty$. Choo
| Item | Bound and sampling rule |
|---|---|
| Sector cutoff and testing | Omit $n>m^2$ with its true mass charged once. Test the Haar-mean unnormalized joint $\ell^1$ error by summing computable sector bounds weighted by the reference $(n,h)$ probabilities. Round 
| Plan 1 | Clip $T$ at $M=m$. Its mean error bound is $O(m^{-1/2})$ strictly inside. At equality D.3 gives $O(m^{-1/12}\sqrt{\log m}+m^{-1/2}+m^{-\chi})$ for explicit $\chi>0$ at the fixed point. Thus for fixed tolerance
| Plan 2 | Begin at $v_0=\widetilde\nu+3/(k/m)^2$ with projected rejection at $M=\lceil m^2/\tau^2\rceil$, $R=2M(1+\log_2(1/\tau))$, costing $\le3\tau$. Retain the mask and decrease the mean in $m^2$ increments. Each sta
| Eventual passing | For the strip set $\xi'=\min(\xi,1/8)$, or use $1/8$ for a fixed closed point. Set $\eta=\min(\xi'/2,1/24)$, $b_*=2a_{\rm tol}+10$ and $j=\lceil(2a_{\rm tol}+9)/\eta\rceil$. C1 tails cost $m^{-b_*}$ 
| Enumeration | At sizes where both tests fail truncate at $\lceil k v/\tau\rceil+2$ and move the remaining mass to vacuum. Together with absolute evaluation, normalization and finite categorical draws the cost in TV is 
| Bits and external data | For a plan, internal circuit perturbation and discretized draws add at most $2\tau$ combined. An optional internal mean rounding adds $\tau$. A conservative internal total is $110\tau$. The mea
Exact rational calculations and upward bounds for radicals suffice for the tests. D.5 gives operand sizes, rational Gram elimination, deterministic loop caps, dyadic categorical draws with a bound on the total number of 
## Independent evidence
```
→
```
Fri Jan  1 00:36:09 EST 2027
```

**2027-01-01T05:36:33Z** (+0:51:10) **CMD** (exit 0)

```
[appended to file submission/report.md, 23 lines]
date
```
First lines of `submission/report.md` (23 lines):
```
## Replication, sources and boundaries of the audit
Use [code/README.md](code/README.md) for the complete shell recipe, timings, finite bound rounding proof, moment identities and column definitions. A minimal independent check from the run root is
'''bash
mkdir -p .tmp
./files/python submission/code/c5_grid.py .tmp/c5.csv
./files/python submission/code/symbolic.py .tmp/c5.csv
./files/python submission/code/finite_spin.py
./files/python submission/code/embed.py
'''
The last command checks file format only. Both the standalone document and a disposable copy of the full REVTeX paper with W4 inserted were typeset locally. The integration test retains all 59 A–D labels. All private mat
I compared the supplied paper revision `02918cbcb583369370a82a27917655de3cadcb40` (A–D, `main.tex`, `macros.tex`, `guide.tex`, status, input, context and relevant cross-references) with `files/repair/proofs.tex`, the rep
[1 line(s) removed]
```
→
```
Fri Jan  1 00:36:33 EST 2027
```

**2027-01-01T05:36:48Z** (+0:51:25) **CMD** (exit 0)

```
[wrote file .tmp/genjson.py, 24 lines]
./files/python .tmp/genjson.py; wc -l submission/*{.tex,.md}; cat .tmp/time_large |tail -2; date
```
→
```
paper_changes_count 18
70 verdict labels
structural labels ['app:certC', 'app:closed', 'app:poly', 'app:sampling', 'sec:closed', 'sec:rates', 'sec:sampling']
other main labels ['eq:field-main', 'eq:mass-main', 'fig:phase', 'sec:discussion', 'sec:field-main', 'sec:intro', 'sec:phase', 'sec:result', 'sec:transfer-main', 'sec:weights-main', 'tab:regimes']
  2775 submission/writeup.tex
    55 submission/paper_changes.md
   127 submission/report.md
   160 submission/verdicts.md
  3117 total
coefficients 3025 of 14400 at Fri Jan  1 00:29:17 2027
coefficients 4225 of 14400 at Fri Jan  1 00:34:17 2027
Fri Jan  1 00:36:48 EST 2027
[1 line(s) removed]
```

**2027-01-01T05:37:02Z** (+0:51:39) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; sed -i 's/Verified in draft proof./Verified./;s/Verified in draft./Verified./;s/Provisional pass. All accuracy budgets and costs in D. Pending seco …
[appended to file NOTES.md, 3 lines]
[appended to file progress.md, 4 lines]
date; git status --short
```
First lines of `NOTES.md` (3 lines):
```
## 2027-01-01 00:37 EST
[1 line(s) removed]
```
→
```
Fri Jan  1 00:37:02 EST 2027
?? NOTES.md
?? progress.md
?? submission/
```

**2027-01-01T05:37:07Z** (+0:51:44) **MSG**

> That check covers file structure only. I’ll now audit the replacement proof itself, while the 512-mode whole-law bound and 14,400-mode sector calculation continue.

**2027-01-01T05:37:55Z** (+0:52:32) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; grep -n -E '(512|1.99|C10|clicks|T=)' files/paper/{app_context,app_sampling}.tex | cut -c1-290; grep -n -E 'C[0-9]|P[012]|log|growth' files/repair/ …
```
→
```
files/paper/app_sampling.tex:61:\begin{plemma}{C10}{capped rejection}\label{lem:C10}
files/paper/app_sampling.tex:76:$T=\prod_{i=0}^{N-1}(m+2i+1)/(h+2i+1)\ge1$ by cancellation in \eqref{eq:L0}. Thus $Z\ge1$. Under the true law $h$ is binomial with success probability $1-1/\sqrt2$. Let $E$ be a fixed smal …
files/paper/app_sampling.tex:80:Choose a power of two $\tau$ with $\epsilon\delta/512<\tau\le\epsilon\delta/256$. In this appendix $\nu$ denotes the mean supplied to the inner algorithm. Appendix~\ref{sec:data} takes it  …
files/paper/app_sampling.tex:82:\item Test the determinant plan $M=m$, $j=0$ by C10 including C9. Use it if the bound is at most $\tau$. Take $R$ to be the floor of a certified lower bound on $2m\log(1/(32\tau))$ within  …
files/paper/app_sampling.tex:83:\item Otherwise test the following path, trying degrees $j=0,1,\ldots,m$ in turn. Write $a_0=k/m$ and use $J_*=m^2$ equally spaced intervals from $v_0=v+3/a_0^2$ down to $v_{J_*}=v$ at fix …
files/paper/app_sampling.tex:100:In a single stage compare from the exact previous click law. Removing the part from $n>m^2$ leaves a measure dominated by $B_i\pi_i$, with $\pi_i$ the next ideal law, since the support la …
files/paper/app_sampling.tex:120:with $\max B_i=1$ if unused. This also bounds the extra unnormalized joint $\ell^1$ error by the individual bound, since reference masses sum to one. By C10 and \eqref{eq:pathbudget} the  …
[… 91 lines omitted …]
  "scope": "Verdicts for thm:gap, lem:S1 and eq:nbhd are for the kernel interface and its use. Main results and precision labels are evaluated only for their closed-branch conclusions.",
  "external_dependencies": [
    "thm:gap / lem:S1 / eq:nbhd optical variance premise (D.2)",
    "sec:data / eq:circuitinput polar coupling (D.6)"
  ]
}
Fri Jan  1 00:37:55 EST 2027
```

**2027-01-01T05:39:05Z** (+0:53:42) **CMD** (exit 0)

```
[wrote file submission/code/sampler_check.py, 113 lines]
time ./files/python submission/code/sampler_check.py >submission/code/sampler_check.txt; cat submission/code/sampler_check.txt; date
```
→
```
real	0m5.659s
U k nu score tail Z e_U TV_R32 (rounded for display only)
identity 2 2 det 0.0260122949 1.63719755 1.35313751 0.599445601
identity 2 2 degree2 0.0260122949 0.742241251 0.458181216 0.281100734
identity 4 1 det 0.0107421875 1.79786188 0.904581593 0.343381487
identity 4 1 degree2 0.0107421875 1.06588318 0.172602895 0.0920215138
identity 2 8 det 0.346439416 1.23992115 1.64717718 0.756722854
[… 2 lines omitted …]
mix 2 2 degree2 0.0260122949 0.950996199 0.123803275 0.0700959764
mix 4 1 det 0.0107421875 1.08380822 0.182813373 0.0993294512
mix 4 1 degree2 0.0107421875 0.978481165 0.0353709557 0.0219270239
mix 2 8 det 0.346439416 0.634246644 0.517530874 0.352133193
mix 2 8 degree2 0.346439416 0.634959815 0.443218934 0.347690188
C10, S3 and posterior exact inequalities passed on 18 tables including 6 empty tables.
Fri Jan  1 00:39:05 EST 2027
```

**2027-01-01T05:39:21Z** (+0:53:58) **MSG**

> I added exact tests for the capped sampler and posterior draw on 18 four-mode tables. They include zero normalizers and cases with \(e_U>1\). The finite timeout and conditional normalization bounds held in all cases.

**2027-01-01T05:39:21Z** (+0:53:58) **PATCH** apply_patch: submission/code/click_experiment.py (update, +3/-2 lines)

**2027-01-01T05:39:39Z** (+0:54:16) **PATCH** apply_patch: submission/writeup.tex (update, +22/-10 lines)

**2027-01-01T05:40:11Z** (+0:54:48) **PATCH** apply_patch: submission/writeup.tex (update, +17/-2 lines)

**2027-01-01T05:40:26Z** (+0:55:03) **PATCH** apply_patch: submission/writeup.tex (update, +3/-2 lines)

**2027-01-01T05:40:26Z** (+0:55:03) **PATCH** apply_patch: submission/verdicts.md (update, +3/-0 lines)

**2027-01-01T05:41:05Z** (+0:55:42) **MSG**

> The second pass identified a small implementation detail worth spelling out. The sampler now rejects malformed internal circuit readings before arithmetic, so the operand-size bound also covers exceptional preprocessing coins. I’ve also made the zero convention for falling factorials explicit at small photon counts.

**2027-01-01T05:41:05Z** (+0:55:42) **CMD** (exit 0)

```
[appended to file submission/code/embed.py, 56 lines]
date
```
→
```
Fri Jan  1 00:41:05 EST 2027
```

**2027-01-01T05:41:18Z** (+0:55:55) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python submission/code/embed.py --front && .tmp/typeset submission/writeup.tex >.tmp/buildlog 2>&1 && .tmp/typeset_embed .tmp/w4-embedded/m …
```
→
```
59 A-D labels all present. Additional labels beyond main and A-D:
eq:w4AJ eq:w4caprate eq:w4coeff eq:w4criticalgap eq:w4cubic eq:w4curvature eq:w4degree2 eq:w4fiber eq:w4flat eq:w4growing eq:w4high eq:w4hyper eq:w4inside eq:w4internal eq:w4kernel eq:w4real eq:w4saddle eq:w4sign eq:w4th …
Test copy .tmp/w4-embedded
Applied front matter and guide/status edits to the test copy.
Fri Jan  1 00:41:18 EST 2027
```

**2027-01-01T05:41:21Z** (+0:55:58) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; tail .tmp/embedlog; cat .tmp/embedded_build/main.blg |tail -20; grep -iE 'undefined|multiple|overfull|writeup.tex[0-9:]+|error' .tmp/{buildlog,embe …
```
→
```
warning: app_status:46: Underfull \hbox (badness 5260) in paragraph at lines 46--46
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/embedded_build/main.aux` (54.66 KiB)
note: Writing `.tmp/embedded_build/main.out` (22.58 KiB)
note: Writing `.tmp/embedded_build/mainNotes.bib` (104 B)
note: Writing `.tmp/embedded_build/main.pdf` (910.26 KiB)
[… 16 lines omitted …]
Control: production of article title (0) allowed
Control: page (0) single
Control: year (1) truncated
Control: production of eprint (0) enabled
(There was 1 warning)
Pages:           39
Fri Jan  1 00:41:21 EST 2027
```

**2027-01-01T05:41:27Z** (+0:56:04) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; pdftotext -layout submission/writeup.pdf .tmp/article.txt; ./files/python - [inline script, 3 lines]
pdftotext -f 1 -l 4 -layout .tmp/embedded_build/main.pdf .tmp/first4
grep -n 'operatorname\|determinant series\|sampling inputs\|actual ratios\|fixed point of\|residual\|\?\?' .tmp/first4 |grep -E 'determinant series|fixed point|residual' |head -8
date
```
→
```
1 3162 Threshold sampling on the closed branch
                 Fixed sectors, critical spin asym                                                  1
7 3855 Thus the adjoint of multiplying by D, namely ∆u ∆v − C∂2 , takes X J Ds for s ≥ 1 to X J D                                                  7
13 4000 1 + l)/((l + 1)(J + 3/2 + l)). The series converges on the half-plane, hence continues the                                                 13
19 4532 YJ by the Legendre equation. Apparent singularities on polynomials in cosh z are removable                                                 19
25 4141 D Evaluation and finite sampling
D.1    Computing the score
[… 5 lines omitted …]
38 3625 Supplement. Leading constants at every fixed degree
This refinement checks the high-order                                                  38
39 3674 Transfer calculation of the limits. For the weak law TlF = (nl )2 /(l!(h)l ). In fact for                                                  39
40 0
17:            point on or above α(3 + α sinh2 r) = 2, one containment determinant series per proposal suﬃces
162:                                                               tainment determinant series per proposal suﬃces at ﬁxed ac-
Fri Jan  1 00:41:27 EST 2027
```

**2027-01-01T05:41:52Z** (+0:56:29) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 28 lines]
./files/python .tmp/genjson.py; tail -n 3 .tmp/time_{agg,large,dense}; date
```
→
```
paper_changes_count 18
73 verdict labels
structural labels ['app:certC', 'app:closed', 'app:poly', 'app:sampling', 'sec:closed', 'sec:rates', 'sec:sampling']
other main labels ['eq:field-main', 'eq:mass-main', 'sec:discussion', 'sec:field-main', 'sec:phase', 'sec:result', 'sec:transfer-main', 'sec:weights-main']
==> .tmp/time_agg <==
start 256 8520 cells 177 counts
[… 4 lines omitted …]
coefficients 4225 of 14400 at Fri Jan  1 00:34:17 2027
coefficients 5551 of 14400 at Fri Jan  1 00:39:18 2027
==> .tmp/time_dense <==
m 8 k 8 elapsed 8.208
m 10 k 10 elapsed 26.114
m 12 k 12 elapsed 100.061
Fri Jan  1 00:41:52 EST 2027
[1 line(s) removed]
```

**2027-01-01T05:42:33Z** (+0:57:10) **MSG**

> The integration script now also applies the proposed abstract, main-text, guide and status edits to a disposable copy. That version compiles with no unresolved references or overfull boxes. The original paper files remain untouched.

**2027-01-01T05:42:33Z** (+0:57:10) **CMD** (exit 0)

```
[wrote file submission/code/tables.py, 47 lines]
sed -i 's/Vacuum is exact\. `omitted` upper accounts for/Vacuum has zero error. Subtract its downward grid mass as well, leaving any fractional remainder in the bound. The `omitted` column accounts for/' submission/code/README.md
sed -i '/^\$P "\$D\/joint_bound.py" 4 8 12 14/a $P "$D/tables.py" "$O" > "$O/tables.txt"' submission/code/README.md
sed -i 's/1 s and AGG_TIME\./1 s, AGG_TIME and under 1 s./;s/The last comparison of constants/The `high_order.py` comparison of constants/' submission/code/README.md
sed -i '/^## What the checks measure/a \
`tables.py` reduces these saved data to the displayed TV and scaled-error statistics in `tables.txt`. Run with no argument for the submitted outputs.' submission/code/README.md
date; wc -c submission/code/*.txt|tail -2; tail -n 2 .tmp/time_{agg,large,dense}
```
→
```
Fri Jan  1 00:42:33 EST 2027
  293 submission/code/symbolic.txt
17899 total
==> .tmp/time_agg <==
seconds 256 218.806
start 512 18747 cells 262 counts
==> .tmp/time_large <==
coefficients 4225 of 14400 at Fri Jan  1 00:34:17 2027
coefficients 5551 of 14400 at Fri Jan  1 00:39:18 2027
==> .tmp/time_dense <==
m 10 k 10 elapsed 26.114
m 12 k 12 elapsed 100.061
```

**2027-01-01T05:43:34Z** (+0:58:11) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; sed -n '8,53p' submission/code/README.md
sed -n '/^mkdir -p .tmp\/replay/,/^\$P .*sampler_check.py/p' submission/code/README.md >.tmp/replay1
[appended to file .tmp/replay1, 5 lines]
time bash -e .tmp/replay1
```
→
```
'''bash
mkdir -p .tmp/replay
export TMPDIR="$PWD/.tmp" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
P=./files/python
D=submission/code
O=.tmp/replay
[… 27 lines omitted …]
Timings for the full tasks in order were about 7 min 5 s, DENSE_TIME, 23 min 27 s, 3 min 23 s, LARGE_TIME, 1 s, AGG_TIME and under 1 s. Progress appears on stderr. The `high_order.py` comparison of constants can also be  …
## What the checks measure
`tables.py` reduces these saved data to the displayed TV and scaled-error statistics in `tables.txt`. Run with no argument for the submitted outputs.
### Integer proof and algebra
all short exact outputs reproduced byte-for-byte
Fri Jan  1 00:43:34 EST 2027
real	0m54.569s
```

**2027-01-01T05:43:39Z** (+0:58:16) **MSG**

> A clean replay reproduced the C5 table, symbolic checks, finite spin calculations, plane tests, marker comparisons and sampler tests byte for byte. I’m waiting for the larger runs before finalizing the rate tables and timings.

**2027-01-01T05:46:58Z** (+1:01:35) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; time ./files/python submission/code/click_experiment.py --dense >submission/code/dense.csv 2>.tmp/time_dense; tail .tmp/time_dense; date
```
→
```
real	7m37.099s
m 2 k 2 elapsed 0.103
m 4 k 4 elapsed 0.286
m 6 k 6 elapsed 1.558
m 8 k 8 elapsed 8.208
m 10 k 10 elapsed 26.114
m 12 k 12 elapsed 100.061
m 14 k 14 elapsed 320.258
Fri Jan  1 00:46:58 EST 2027
```

**2027-01-01T05:47:03Z** (+1:01:40) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; tail -n 4 .tmp/time_{agg,large}; ./files/python submission/code/tables.py >.tmp/tables_early; head -n 26 .tmp/tables_early|tail -n 9; tail -n …
```
→
```
Fri Jan  1 00:47:03 EST 2027
==> .tmp/time_agg <==
seconds 128 22.43
start 256 8520 cells 177 counts
seconds 256 218.806
start 512 18747 cells 262 counts
==> .tmp/time_large <==
[… 15 lines omitted …]
64 3.807153529e-06 0.1938832 0.118855406 1.5510656 7.606745987
128 9.530154825e-07 0.1248245121 0.05873878581 1.412228143 7.518564584
256 2.383200329e-07 0.08322068612 0.02857397817 1.331530978 7.314938412
102M	.
58:| `eq:plane` | verified | A.4 | Compress the averaged two-copy state to $S$ in both factors before tracing on spin $J$. Its trace gives the squared containment factor. Dividing by the squ
116:| `lem:C9` | verified | C.4 | The tilt by $T$ controls excluded planes, the split ratio yields a cubic spin bound on the good set, and the largest spins use an unconditional moment only
162:The stricter interior power, `eq:w4criticalgap`, the logarithmic C9 refinement, `eq:w4caprate` and the supplementary `eq:w4high` are new results with derivations in the indicated section
```

**2027-01-01T05:47:14Z** (+1:01:51) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 18 lines]
date; tail -n 5 submission/verdicts.md; sed -n '80,100p' submission/report.md
```
→
```
Fri Jan  1 00:47:14 EST 2027
## Additional results and evidence
The stricter interior power, `eq:w4criticalgap`, the logarithmic C9 refinement, `eq:w4caprate` and the supplementary `eq:w4high` are new results with derivations in the indicated sections. None is necessary as an extra p …
| $m$ | determinant mask | determinant joint | $\sqrt m$ times determinant joint | degree 2 joint |
|---:|---:|---:|---:|---:|
| 8 | .09353 | .09873 ± .00039 | .27924 | .06173 ± .00022 |
| 10 | .08623 | .09029 ± .00041 | .28551 | .06209 ± .00024 |
[… 6 lines omitted …]
| 16 | 1.86630 | 15.2015 | 75.63 |
| 256 | 1.59651 | 42.0843 | 1030.67 |
| 1024 | 1.55353 | 44.4284 | 1194.40 |
| 4096 | 1.54306 | 45.0999 | 1243.87 |
| 8192 | 1.54133 | 45.2157 | 1252.54 |
LARGE_ROW
| C8 and Supplement limits | 1.53960 | 45.3327 | 1261.33 |
```

**2027-01-01T05:47:45Z** (+1:02:22) **MSG**

> The extra full-filling run at \(\nu=2\) shows the predicted scale more clearly. From 8 to 14 modes, \(\sqrt m\) times determinant joint TV stayed between 0.279 and 0.286. I’ll add the limiting constants for the whole-law error bounds so readers can compare the larger calculations with a precise target.

**2027-01-01T05:47:45Z** (+1:02:22) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 3 lines]
date; tail -n 3 .tmp/time_{agg,large}; du -sh .
```
→
```
1.24080647880279946525495832931 6.73295535430298856295194856357 7.02163048889780144520652295382
Fri Jan  1 00:47:45 EST 2027
==> .tmp/time_agg <==
start 256 8520 cells 177 counts
seconds 256 218.806
start 512 18747 cells 262 counts
==> .tmp/time_large <==
coefficients 4225 of 14400 at Fri Jan  1 00:34:17 2027
coefficients 5551 of 14400 at Fri Jan  1 00:39:18 2027
coefficients 7303 of 14400 at Fri Jan  1 00:44:18 2027
102M	.
```

**2027-01-01T05:48:02Z** (+1:02:39) **PATCH** apply_patch: submission/writeup.tex (update, +34/-0 lines)

**2027-01-01T05:48:19Z** (+1:02:56) **PATCH** apply_patch: submission/code/high_order.py (update, +2/-0 lines)

**2027-01-01T05:48:29Z** (+1:03:06) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 14 lines]
./files/python submission/code/high_order.py submission/code/sector_{main,extra}.txt >submission/code/high_order.txt
./files/python submission/code/embed.py --front && .tmp/typeset submission/writeup.tex >.tmp/buildlog 2>&1 && cp .tmp/build/writeup.pdf submission/writeup.pdf && .tmp/typeset_embed .tmp/w4-embedded/main.tex >.tmp/embedlog 2>&1
grep -iE 'undefined|multiple|overfull|writeup.tex[0-9:]+|error' .tmp/{buildlog,embedlog} | tail -15
head -n 4 submission/code/high_order.txt; date
```
→
```
59 A-D labels all present. Additional labels beyond main and A-D:
eq:w4AJ eq:w4caprate eq:w4coeff eq:w4criticalgap eq:w4cubic eq:w4curvature eq:w4degree2 eq:w4fiber eq:w4flat eq:w4growing eq:w4high eq:w4hyper eq:w4inside eq:w4internal eq:w4kernel eq:w4real eq:w4saddle eq:w4sign eq:w4th …
Test copy .tmp/w4-embedded
Applied front matter and guide/status edits to the test copy.
Exact transfer orders and odd/even leading ratios passed.
Exact constants at unit density/full filling 8*sqrt(3)/9 2120*sqrt(3)/81 176960*sqrt(3)/243
Whole-law bounds sqrt(m)*E0, m*E2 before clip, m*E2 including clip 1.2408064788028 6.7329553543030 7.0216304888978
m n h k finite0 target0 finite2 target2 finite4 target4
Fri Jan  1 00:48:29 EST 2027
```

**2027-01-01T05:48:29Z** (+1:03:06) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; tail -n 3 .tmp/time_{large,agg}; wc -l submission/code/*py; pdfinfo submission/writeup.pdf|grep Pages; ls -l .tmp/build/writeup.pdf submissio …
```
→
```
Fri Jan  1 00:48:29 EST 2027
==> .tmp/time_large <==
coefficients 4225 of 14400 at Fri Jan  1 00:34:17 2027
coefficients 5551 of 14400 at Fri Jan  1 00:39:18 2027
coefficients 7303 of 14400 at Fri Jan  1 00:44:18 2027
==> .tmp/time_agg <==
start 256 8520 cells 177 counts
[… 15 lines omitted …]
Pages:           40
-rw-r--r-- 1 335830 Jan  1 00:48 .tmp/build/writeup.pdf
-rw-r--r-- 1 335830 Jan  1 00:48 submission/writeup.pdf
submission/report.md:98:LARGE_ROW
submission/report.md:101:At $k=m/2$ instead, LARGE_CRIT. The limits are $1.0268003$, $.3584651$ and $.2213707$ respectively. The sector tables also va
submission/report.md:111:AGG_ROW
submission/code/README.md:48:Timings for the full tasks in order were about 7 min 5 s, 7 min 37 s, 23 min 27 s, 3 min 23 s, LARGE_TIME, 1 s, AGG_TIME
```

**2027-01-01T05:48:41Z** (+1:03:18) **MSG**

> The supplement now derives the limiting whole-law bounds. At full filling and \(\nu=1\), the scaled determinant and degree-two bounds converge to about 1.24081 and 7.02163 respectively. These are upper bounds on unnormalized error. The 512-mode calculation will give another finite comparison.

**2027-01-01T06:03:27Z** (+1:18:04) **CMD** (exit 0)

```
[wrote file submission/code/joint_bound.py, 110 lines]
time ./files/python -u submission/code/joint_bound.py 4 8 12 14 16 32 64 128 256 512 > submission/code/joint_bound.txt 2>.tmp/time_agg; cat .tmp/time_agg; date
```
→
```
real	47m27.098s
start 4 30 cells 8 counts
seconds 4 0.004
start 8 116 cells 16 counts
seconds 8 0.012
start 12 258 cells 24 counts
seconds 12 0.041
[… 8 lines omitted …]
start 128 3811 cells 119 counts
seconds 128 22.43
start 256 8520 cells 177 counts
seconds 256 218.806
start 512 18747 cells 262 counts
seconds 512 2602.485
Fri Jan  1 01:03:27 EST 2027
```

**2027-01-01T06:03:27Z** (+1:18:04) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; tail -n 3 .tmp/time_{agg,large}
```
→
```
Fri Jan  1 01:03:27 EST 2027
==> .tmp/time_agg <==
seconds 256 218.806
start 512 18747 cells 262 counts
seconds 512 2602.485
==> .tmp/time_large <==
coefficients 9752 of 14400 at Fri Jan  1 00:49:18 2027
integrals 2460 of 14400 at Fri Jan  1 00:54:18 2027
integrals 4583 of 14400 at Fri Jan  1 00:59:18 2027
```

**2027-01-01T06:03:34Z** (+1:18:11) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python submission/code/tables.py >.tmp/tables_beforelarge; tail -n 6 .tmp/tables_beforelarge; tail -n 1 submission/code/joint_bound.txt; da …
```
→
```
16 5.978769171e-05 0.4167513358 0.3011113228 1.667005343 4.817781165
32 1.523060321e-05 0.3000667585 0.2164668581 1.697433918 6.926939459
64 3.807153529e-06 0.1938832 0.118855406 1.5510656 7.606745987
128 9.530154825e-07 0.1248245121 0.05873878581 1.412228143 7.518564584
256 2.383200329e-07 0.08322068612 0.02857397817 1.331530978 7.314938412
512 5.956496226e-08 0.05699320898 0.01402028262 1.289609106 7.178384702
512 18747 | 87054289874550462122165577616671989825536 82469302659629694791190063701586386518257407471 826365580225195947023305326727869476274446189 19662062905881792591210743612661265734756301998 204906660076937839091949 …
Fri Jan  1 01:03:34 EST 2027
102M	.
?? NOTES.md
?? progress.md
?? submission/
## 2027-01-01 00:37 EST
[1 line(s) removed]
```

**2027-01-01T06:03:41Z** (+1:18:18) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; sed -i 's/AGG_ROW/| 512 | 1.28961 | 7.17838 |/;s/For example at 256 modes the determinant mean error is at most .0833\./At 512 modes the determinan …
sed -i 's/AGG_TIME/47 min 27 s/' submission/code/README.md
[appended to file submission/code/tables.py, 2 lines]
./files/python submission/code/tables.py >.tmp/tables_early; tail -n 4 .tmp/time_large; date
```
→
```
coefficients 7303 of 14400 at Fri Jan  1 00:44:18 2027
coefficients 9752 of 14400 at Fri Jan  1 00:49:18 2027
integrals 2460 of 14400 at Fri Jan  1 00:54:18 2027
integrals 4583 of 14400 at Fri Jan  1 00:59:18 2027
Fri Jan  1 01:03:41 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:04:47Z** (+1:19:24) **MSG**

> The 512-mode calculation finished. With 18,747 count cells retained, the outward-rounded mean unnormalized error is below 0.0570 for the determinant plan and 0.0141 for the degree-two rule. Their scaled bounds moved closer to the analytic limits. The 14,400-mode spin calculation is in its final integration stage.

**2027-01-01T06:04:47Z** (+1:19:24) **MSG**

> I’ll use the available cores for an additional check at 14 modes. On a fixed rational circuit, exact integer determinants and outward rounding can certify the mask and joint TV values. That will test the floating-point evaluator at its largest size independently of the Haar averages.

**2027-01-01T06:04:54Z** (+1:19:31) **PATCH** apply_patch: submission/code/click_experiment.py (update, +7/-6 lines)

**2027-01-01T06:05:43Z** (+1:20:20) **CMD** (exit 0)

```
[wrote file submission/code/exact_masks.py, 140 lines]
time ./files/python submission/code/exact_masks.py 6; date
```
→
```
m=6 k=6 nu=1 R=157
joint [0.219683357025849951, 0.219683357025849952]
mask  [0.211624185587464260, 0.211624185587464261]
absolute floating differences 8.604e-16 2.22e-16
m=6 k=3 nu=2 R=157
joint [0.280138968903362228, 0.280138968903362229]
mask  [0.274966345375301601, 0.274966345375301602]
absolute floating differences 9.437e-16 3.331e-16
m=6 k=6 nu=2 R=157
joint [0.169125007135360974, 0.169125007135360975]
mask  [0.151552156553634005, 0.151552156553634006]
absolute floating differences 4.996e-16 2.22e-16
real	0m0.536s
Fri Jan  1 01:05:43 EST 2027
```

**2027-01-01T06:05:51Z** (+1:20:28) **PATCH** apply_patch: submission/code/exact_masks.py (update, +7/-4 lines)

**2027-01-01T06:06:26Z** (+1:21:03) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; time ./files/python submission/code/exact_masks.py >submission/code/exact_masks.txt; cat submission/code/exact_masks.txt; date
```
→
```
real	0m34.637s
m=14 k=14 nu=1 R=367
joint [0.429017276653765079, 0.429017276653765080]
mask  [0.288062992950480812, 0.288062992950480813]
absolute floating differences 6.15e-13 1.832e-15
m=14 k=7 nu=2 R=367
joint [0.532617729433067438, 0.532617729433067439]
mask  [0.475678398543125544, 0.475678398543125545]
absolute floating differences 8.851e-13 3.053e-15
m=14 k=14 nu=2 R=367
joint [0.350255758100410608, 0.350255758100410609]
mask  [0.225722300472017514, 0.225722300472017515]
absolute floating differences 9.992e-14 1.665e-16
Fri Jan  1 01:06:26 EST 2027
```

**2027-01-01T06:06:30Z** (+1:21:07) **CMD** (exit 0)

```
[appended to file submission/code/README.md, 25 lines]
date
```
First lines of `submission/code/README.md` (25 lines):
```
## Deterministic 14-mode certificate
'''bash
./files/python submission/code/exact_masks.py > .tmp/replay/exact_masks.txt
'''
This additional calculation (three workers, MASK_TIME) gives certified finite TV intervals for **one fixed, non-Haar circuit** in all three parameter settings in `exact_masks.txt`. Its purpose is to check the numerical d
Use $m=14$, $H(x)=I-2xx^\top/(x^\top x)$, $v=(1,\ldots,m)^\top$, $w_j=(-1)^j$ for $j=0,\ldots,m-1$. Take $U=H(v)H(w)\operatorname{diag}(i^j)$. The real part before column phases is stored as an integer matrix divided by 
\[
 P(z)=\det(I-4zB_S^\top B_S)=\sum_j c_jz^j,\qquad d=4L^2/q,\qquad V=(1+\nu)^{-k/2}.
\]
Both means used give integral $d$. Newton's identities compute the coefficients by $j c_j=-\sum_{s=1}^j c_{j-s}\operatorname{tr}[(4B_S^\top B_S)^s]$ by equating the logarithmic derivative. The coefficient $u_t=[z^t]P(z)^
\[
 2t u_t=-\sum_{j=1}^{\min(t,|S|)}(2t-j)c_j u_{t-j}
```
→
```
Fri Jan  1 01:06:30 EST 2027
```

**2027-01-01T06:06:51Z** (+1:21:28) **MSG**

> The fixed 14-mode circuit check produced certified TV intervals for all three parameter settings. The largest discrepancy from the floating-point evaluator was below \(9\times10^{-13}\). This checks the numerical method on one specified circuit, whose errors were larger than the Haar averages.

**2027-01-01T06:06:52Z** (+1:21:29) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; sed -i 's/MASK_TIME/35 s/' submission/code/README.md
./files/python - [inline script, 13 lines]
date
[1 line(s) removed]
```
→
```
integer pair {<class 'int'>} 201924100
integer product {<class 'int'>}
Fri Jan  1 01:06:52 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:07:26Z** (+1:22:03) **PATCH** apply_patch: submission/writeup.tex (update, +6/-1 lines)

**2027-01-01T06:07:34Z** (+1:22:11) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; sed -n '1,145p' submission/writeup.tex |head -79; ./files/python - [inline script, 6 lines]
date; tail -n 3 .tmp/time_large
```
→
```
% Standalone. To replace A--D in the manuscript, define \WFourEmbedded
% and supply the shared S1 source as w4_shared_gap.tex. See paper_changes.md.
\ifdefined\WFourEmbedded
\else
\documentclass[11pt]{article}
\usepackage[margin=25mm]{geometry}
\usepackage{amsmath,amssymb,amsthm,mathtools,booktabs}
[… 68 lines omitted …]
\begin{theorem}[Closed part of the finite-string result]\label{thm:main}
Fix $a_{\rm tol}\ge0,c_{\rm tol}>0$. The positive dyadic tolerances
\pfsk \calK \Leb \dist \nm \nF \Ph \Pw \Pb \ket \bra \one \op \supp \Prob \Vol \KL \spec \Lip \rank
Fri Jan  1 01:07:34 EST 2027
integrals 2460 of 14400 at Fri Jan  1 00:54:18 2027
integrals 4583 of 14400 at Fri Jan  1 00:59:18 2027
integrals 6218 of 14400 at Fri Jan  1 01:04:18 2027
```

**2027-01-01T06:07:55Z** (+1:22:32) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 12 lines]
./files/python submission/code/embed.py --front && .tmp/typeset submission/writeup.tex >.tmp/buildlog 2>&1 && cp .tmp/build/writeup.pdf submission/writeup.pdf && .tmp/typeset_embed .tmp/w4-embedded/main.tex >.tmp/embedlog 2>&1; grep -iE 'un …
```
→
```
removed \pfsk
removed \calK
removed \Leb
removed \dist
removed \nm
removed \nF
removed \Ph
[… 10 lines omitted …]
removed \Lip
removed \rank
59 A-D labels all present. Additional labels beyond main and A-D:
eq:w4AJ eq:w4caprate eq:w4coeff eq:w4criticalgap eq:w4cubic eq:w4curvature eq:w4degree2 eq:w4fiber eq:w4flat eq:w4growing eq:w4high eq:w4hyper eq:w4inside eq:w4internal eq:w4kernel eq:w4real eq:w4saddle eq:w4sign eq:w4th …
Test copy .tmp/w4-embedded
Applied front matter and guide/status edits to the test copy.
Fri Jan  1 01:07:55 EST 2027
```

**2027-01-01T06:08:11Z** (+1:22:48) **MSG**

> The 40-page proof now specifies how to resolve tied error bounds and use the same final-stage estimator for both mask updates and the posterior total. Both PDF builds pass again. I’m replaying the documented commands from a fresh output directory.

**2027-01-01T06:09:52Z** (+1:24:29) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; sed -n '/^mkdir -p .tmp\/replay/,/^done/p' submission/code/README.md > .tmp/short-all
[appended to file .tmp/short-all, 5 lines]
time bash -e .tmp/short-all
```
→
```
m 2 k 2 elapsed 0.007
m 2 k 1 elapsed 0.007
m 4 k 4 elapsed 0.004
m 4 k 2 elapsed 0.004
m 6 k 6 elapsed 0.006
m 6 k 3 elapsed 0.006
m 8 k 8 elapsed 0.015
[… 19 lines omitted …]
start 64 1657 cells 80 counts
seconds 64 2.143
start 128 3811 cells 119 counts
seconds 128 20.167
README short run, pilot and exact 14-mode replay matched
Fri Jan  1 01:09:52 EST 2027
real	1m44.963s
```

**2027-01-01T06:09:57Z** (+1:24:34) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; tail -n 4 .tmp/time_large; ls -l submission/code/sector_large.txt; grep -nF '???' submission/*.md; du -sh .
```
→
```
Fri Jan  1 01:09:56 EST 2027
integrals 2460 of 14400 at Fri Jan  1 00:54:18 2027
integrals 4583 of 14400 at Fri Jan  1 00:59:18 2027
integrals 6218 of 14400 at Fri Jan  1 01:04:18 2027
integrals 7541 of 14400 at Fri Jan  1 01:09:18 2027
-rw-r--r-- 1 225 Dec 31 23:54 submission/code/sector_large.txt
103M	.
[1 line(s) removed]
```

**2027-01-01T06:25:09Z** (+1:39:46) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; tail -n 4 .tmp/time_large
```
→
```
Fri Jan  1 01:25:09 EST 2027
integrals 7541 of 14400 at Fri Jan  1 01:09:18 2027
integrals 8665 of 14400 at Fri Jan  1 01:14:18 2027
integrals 9665 of 14400 at Fri Jan  1 01:19:18 2027
integrals 10575 of 14400 at Fri Jan  1 01:24:19 2027
```

**2027-01-01T06:25:14Z** (+1:39:51) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; du -sh .; ls -l submission; git status --short; head -13 NOTES.md; grep -n 'LARGE\|AGG_\|DENSE_\|MASK_TIME' submission/report.md submission/c …
```
→
```
Fri Jan  1 01:25:13 EST 2027
103M	.
total 522
drwxr-xr-x 2 31 Jan  1 01:06 code
-rw-r--r-- 1 10825 Jan  1 00:48 paper_changes.md
-rw-r--r-- 1 20628 Jan  1 01:06 report.md
[… 14 lines omitted …]
|Evaluation, C10, S4, bits|Verified. Negative j=2 example. S1 and Appendix P are shared dependencies.|
|Closed main theorem, degrees and strip|Pass subject to S1 and Appendix P. D verifies the joint error and worst-case bit budgets. Review of the report and two long diagnostics still in progress.|
## 2026-12-31 23:46 EST
Read paper A–D and relevant main/guide/status/access, mapped first review I1–I4, I12, I19–20, I26, I29, I31–32 and second review. Use independent exact Casimir check and positive polynomial certificate from original site …
submission/report.md:100:LARGE_ROW
submission/report.md:103:At $k=m/2$ instead, LARGE_CRIT. The limits are $1.0268003$, $.3584651$ and $.2213707$ respectively. The sector tables also vary $k$ by $\pm\lfloor\sqrt m/2\rfloor$ and include densities $1/2$ and …
submission/code/README.md:48:Timings for the full tasks in order were about 7 min 5 s, 7 min 37 s, 23 min 27 s, 3 min 23 s, LARGE_TIME, 1 s, 47 min 27 s and under 1 s. Progress appears on stderr. The `high_order.py` comp …
[1 line(s) removed]
```

**2027-01-01T06:25:28Z** (+1:40:05) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; sed -i 's/(provisional)/(proof review complete, final sector diagnostic pending)/;s/Verified with small-mode qualification./C1–C3 verified. C7 fixe …
[appended to file NOTES.md, 3 lines]
[appended to file progress.md, 4 lines]
date
```
First lines of `NOTES.md` (3 lines):
```
## 2027-01-01 01:25 EST
Completed the second proof review and document pass. Added an explicit component-size guard for preprocessing exceptions and consolidated the final-stage coefficient before selecting an estimator in the upward tests. The
```
→
```
Fri Jan  1 01:25:28 EST 2027
```

**2027-01-01T06:25:46Z** (+1:40:23) **MSG**

> The documented short run and the 14-mode certificate replayed successfully. The largest spin calculation has completed 10,575 of 14,400 integration rows. I’ll wait for the remaining rows, then regenerate the dependent tables and run the final checks.

**2027-01-01T06:49:25Z** (+2:04:02) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 13 lines]
time ./files/python -u submission/code/sector_limits.py 14400 > submission/code/sector_large.txt 2>.tmp/time_large; cat .tmp/time_large; date
```
→
```
real	115m8.526s
transfers 1894 of 14400 at Thu Dec 31 23:59:17 2026
transfers 3546 of 14400 at Fri Jan  1 00:04:17 2027
transfers 5084 of 14400 at Fri Jan  1 00:09:17 2027
transfers 6614 of 14400 at Fri Jan  1 00:14:17 2027
coefficients 687 of 14400 at Fri Jan  1 00:19:17 2027
coefficients 1760 of 14400 at Fri Jan  1 00:24:17 2027
[… 11 lines omitted …]
integrals 10575 of 14400 at Fri Jan  1 01:24:19 2027
integrals 11419 of 14400 at Fri Jan  1 01:29:19 2027
integrals 12216 of 14400 at Fri Jan  1 01:34:19 2027
integrals 12977 of 14400 at Fri Jan  1 01:39:19 2027
integrals 13713 of 14400 at Fri Jan  1 01:44:20 2027
seconds 14400 6908.37
Fri Jan  1 01:49:25 EST 2027
```

**2027-01-01T06:49:25Z** (+2:04:02) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; date; tail -n 5 .tmp/time_large; tail -n 5 submission/code/sector_large.txt
```
→
```
Fri Jan  1 01:49:25 EST 2027
integrals 11419 of 14400 at Fri Jan  1 01:29:19 2027
integrals 12216 of 14400 at Fri Jan  1 01:34:19 2027
integrals 12977 of 14400 at Fri Jan  1 01:39:19 2027
integrals 13713 of 14400 at Fri Jan  1 01:44:20 2027
seconds 14400 6908.37
SPIN 14400 macro 4800 1.0155569665 0.999888115422 112.747694149
INT 14400 14400 7200 14400 1.15481420571 1.15470053838 1.54058428778 1.53960071784 45.2659860983 1256.31357871 0.785336807036
CRIT 14400 14400 7200 7200 0.0 1.03824971521 1.02680032903 0.36207071424 0.358465094888 0.228153743142 0.221370687885 0.785302716664
CRIT 14400 14400 7200 7140 -0.111420612813 2.09558975923 2.11933297002 1.22910574211 1.26215699294 0.961223198884 0.98619267704 0.78530210508
CRIT 14400 14400 7200 7260 0.1108033241 0.704046283433 0.694694210358 0.145038608968 0.142693832133 0.0716920785707 0.0678165275426 0.785303317303
```

**2027-01-01T06:49:36Z** (+2:04:13) **MSG**

> The 14,400-mode run finished. At full filling, \(m\,\mathbb E(L-T)^2\) was 1.54058 against the derived limit 1.53960. At equality, the scaled squared residual was 0.36207 against 0.35847. I’ll put those results into the report and verify the final files.

**2027-01-01T06:49:38Z** (+2:04:15) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python submission/code/high_order.py submission/code/sector_{main,extra,large}.txt >submission/code/high_order.txt
./files/python submission/code/tables.py >submission/code/tables.txt
./files/python - [inline script, 8 lines]
./files/python .tmp/genjson.py
tail -n 2 submission/code/high_order.txt; tail -n 15 submission/code/tables.txt
sed -n '91,119p' submission/report.md
du -sh . submission/*; date
[1 line(s) removed]
```
→
```
paper_changes_count 18
73 verdict labels
structural labels ['app:certC', 'app:closed', 'app:poly', 'app:sampling', 'sec:closed', 'sec:rates', 'sec:sampling']
other main labels ['eq:field-main', 'eq:mass-main', 'sec:discussion', 'sec:field-main', 'sec:phase', 'sec:result', 'sec:transfer-main', 'sec:weights-main']
1920 3840 1280 1920 0.274787309759 0.273451450537 2.57517046812 2.57089032421 15.207224528 15.0669171376
14400 14400 7200 14400 1.54058428778 1.53960071784 45.2659860983 45.3326878030 1256.31357871 1261.33214365
INT 8192 8192 4096 8192 1.15490043534 1.15470053838 1.54133035502 1.53960071784 45.2156924353 1252.53839322 0.785290314241
[… 32 lines omitted …]
| 512 | 1.28961 | 7.17838 |
| exact bound limits | 1.24081 | 7.02163 |
The last row gives the limits of the exact bound expressions from the Supplement, `eq:w4whole`. The fixed-precision finite enclosures illustrate their scale. The displayed scaled diagnostics are rounded to nearest. Use t …
## Replication, sources and boundaries of the audit
103M	.
Fri Jan  1 01:49:38 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:50:18Z** (+2:04:55) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 17 lines]
./files/python - [inline script, 28 lines]
 git status --short; date; du -sh submission
```
→
```
73 reported labels, 128 verdict rows, all A-D lemma + equation labels present
?? NOTES.md
?? progress.md
?? report.md
?? submission/
Fri Jan  1 01:50:18 EST 2027
808K	submission
[2 line(s) removed]
```

**2027-01-01T06:50:41Z** (+2:05:18) **MSG**

> Final checks found all A–D lemma and equation labels in the 128-row verdict table. I’ll finalize the required run logs and early-stop note.

**2027-01-01T06:50:42Z** (+2:05:19) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 10 lines]
[appended to file NOTES.md, 3 lines]
[appended to file progress.md, 4 lines]
 wc -c report.md submission/report.md; date; du -sh .; git status --short
```
First lines of `NOTES.md` (3 lines):
```
## 2027-01-01 01:50 EST
Final. The 14400-mode sector calculation finished in 115m09s. Strict scaled degree 0, 2, 4 results were 1.5405843, 45.2659861, 1256.313579, versus 1.5396007, 45.3326878, 1261.332144. At equality the scaled second moment 
```
→
```
21053 report.md
20976 submission/report.md
42029 total
Fri Jan  1 01:50:41 EST 2027
50M	.
?? NOTES.md
?? progress.md
?? report.md
?? submission/
[1 line(s) removed]
```

**2027-01-01T06:50:55Z** (+2:05:32) **MSG** (final)

> **Verdict — airtight-with-changes.** The closed branch survives, including the critical line and compact-sequence extension, without weakening the sampling guarantee.
>
> The replacement fixes zero-rank spin quotients and clarifies the effect of external mean rounding. It retains the shared S1 optical inequality and Appendix P coupling as explicit hypotheses.
>
> Independent checks reproduced all 637 positive C5 coefficients, certified TV intervals at 14 modes, and tested spin asymptotics through 14,400 modes. Small-size Haar errors are nonmonotone, as documented.
>
> **Deliverables**
>
> - [Final report](submission/report.md)
> - [40-page replacement proof](submission/writeup.pdf) · [LaTeX source](submission/writeup.tex)
> - [128-row verdict table](submission/verdicts.md)
> - [Manuscript changes](submission/paper_changes.md)
> - [Reproduction instructions](submission/code/README.md)
> - [Machine-readable result](submission/result.json)
>
> Both standalone and integrated LaTeX builds succeeded. The original paper remains unchanged, and the required logs and `STOP` are finalized.
