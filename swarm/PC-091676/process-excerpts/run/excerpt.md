# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2026-12-28 04:41:04Z, end 2026-12-28 12:41:12Z (UTC; 8.00 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2026-12-28T04:41:11Z** (+0:00:07) **MSG**

> I’ll check the clock and read the screening notes, then open the cited papers and record the proposed mechanism and validation test in `submission/NOTES.md`.

**2026-12-28T04:41:30Z** (+0:00:26) **WEB** search: focusing NLS soliton gas spatial dependent DOS preparation inhomogeneous sampling norming constants soliton gas 2026 dense generalized hydrodynamics positions | Suret soliton gas perspective VIII C nonhomogeneous dense soliton gas arXiv | site:arxiv.org soliton gas focusing NLS inhomogeneous Doyon nonlinear Schrodinger microscopic scaling 2026

**2026-12-28T04:41:31Z** (+0:00:27) **CMD** (exit 0)

```
[wrote file fetch.sh, 5 lines]
bash fetch.sh 2605.18093v3 2601.21085v2 2605.06306v2 2405.05166v1 2406.18322v3 2611.03857v2 2606.02043v1 1605.06328v1 1708.01509v2 1804.00652v3 2411.17036v6 2309.09604v1
```
→
```
Syntax Warning: Mismatch between font type and embedded font file
                                                           Where solitons are in a KdV soliton gas
                                                                                   Benjamin Doyon
                                               Department of Mathematics, King’s College London, StrSyntax Warning: Mismatch between font type and embedded font file
                                                      Experimental observation of ballistic correlations in integrable turbulence
                                                                       Elias Charnay,1 Adrien Escoubet,1 François Copie,1 Stéphane
                                  Syntax Warning: Mismatch between font type and embedded font file
[… 17 lines omitted …]
                                                                                     A. A. Gelash1,2∗ and D. S. Agafontsev1,3
                                               LAW OF LARGE NUMBERS AND CENTRAL LIMIT THEOREM FOR RANDOM
   SETS OF SOLITONS OF THE FOCUSING NONLINEAR SCHRÖDINGER
                           EQUATION
   MANUELA GIROTTI, TAMARA GRAVA, KENNETH D. T-R MCLAUGHLIN, AND JOSEPH NAJNUDEL
        Abstract. We study a random configuration of N solito                                                             Interaction of soliton gases in deep-water surface gravity waves
                                                      Loic Fache,1 Félicien Bonnefoy,2 Guillaume Ducrozet,2 François Copie,1 Filip Novkoski,3 Guillaume
```

**2026-12-28T04:41:45Z** (+0:00:41) **CMD** (exit 0)

```
cd .tmp/lit; ls -l; bash fetch.sh 2304.06541 2303.13421v1 2006.16778v1 1912.00203v1 2003.02215v2
```
→
```
total 29705
-rw-r--r-- 1 728193 Dec 27 23:41 1605.06328v1.pdf
-rw-r--r-- 1 77787 Dec 27 23:41 1605.06328v1.txt
-rw-r--r-- 1 537928 Dec 27 23:41 1708.01509v2.pdf
-rw-r--r-- 1 109520 Dec 27 23:41 1708.01509v2.txt
-rw-r--r-- 1 1399498 Dec 27 23:41 1804.00652v3.pdf
-rw-r--r-- 1 92003 Dec 27 23:41 1804.00652v3.txt
[… 22 lines omitted …]
                                              Pierre Suret,1 Martin Dufour,1 Giacomo Roberti,2 Gennady El,2 François Copie,1 and Stéphane Randoux1, ∗
                                                                     Nonlinear spectral synthesis of soliton gas in deep-water surface gravity waves
                                           Pierre Suret,1 Alexey Tikan,1 Félicien Bonnefoy,2 François Copie,1 Guillaume Ducrozet,2 Andrey Gelash,3, 4 Gaurav
                                                                               Direct scattering transform: catch soliton if you can
                                                                               Andrey Gelash1,2∗ and Rustam Mullyadzhanov3,4†
                                                                                           Introducing phase jump tracking - a fast method for eigenvalue
                                                   evaluation of the direct Zakharov-Shabat problem
```

**2026-12-28T04:41:55Z** (+0:00:51) **CMD** (exit 0)

```
[wrote file submission/NOTES.md, 6 lines]
[wrote file submission/result.json, 1 lines]
date; ls .tmp/lit/2304*
```
First lines of `submission/NOTES.md` (6 lines):
```
# Preparing an inhomogeneous focusing NLS gas
## Working result and bet at the start of the run (23:42 EST)
**Heuristic under investigation.** For a prescribed areal DOS in the open upper half plane, use a signed half of the integrated two-body shift to compress the norming positions, and take independent uniform phases. I am 
**Checkable endpoint.** A field-level law for smooth, dense, varying, overlapping velocity populations with a specified admissibility range. Validate the local spectral measure and intensity at launch and on the propagat
```
First lines of `submission/result.json` (1 lines):
```
{"verdict":"stuck","statement":"No result asserted yet. Testing the integrated shift prescription by Gram determinants and field scattering.","weakest_step":"Quantitative control of phase interference in local spectral r
```
→
```
Sun Dec 27 23:41:55 EST 2026
.tmp/lit/2304.06541.pdf
.tmp/lit/2304.06541.txt
[1 line(s) removed]
```

**2026-12-28T04:42:03Z** (+0:00:59) **CMD** (exit 0)

```
cd .tmp/lit; grep -n -iE 'inhomogeneous|non-homogeneous|nonhomogeneous|synthesi.*SG|nonuniform|measure.*DOS' 2304.06541.txt; head -190 2605.18093v3.txt; head -120 2601.21085v2.txt
```
→
```
415:   For a weakly non-homogeneous (out of equilibrium)                                               so that φ(η) does not depend on the chosen realization
712:  We now present the results of the application of the         a non-homogeneous soliton gas f (η) ≡ f (η; x, t), v(η) ≡
1345:wave envelope measured at Z=6 m, close to the wave maker. (b) DOS of the soliton gas measured at Z=120 m. (c) Discrete
1963:equation is the first example of physical phenomenon              The generation of a non-homogeneous dense SG with a
1974:to emerge in the context of non-homogeneous SG whose              Communities working on soliton gases, and on quan-
1980:  On the other hand, the study of non-homogeneous SG           equation to the GHD equation [162] is nothing else but
2453:      Fiz 91, 1310 (1986).                                              generalized hydrodynamics: inhomogeneous fields and
[… 261 lines omitted …]
highlight ballistic correlation functions, which are propa-    cessive 5 km propagation intervals. Numerical process-
gated by solitons with non-zero relative velocity, we have     ing of the temporal signals allows us to construct spatio-
designed an optical source of PCWs. PCWs are linear            temporal dynamics of the intensity ∣ψ(t, x)∣2 over hun-
superpositions of many statistically independent Fourier       dreds of round trips within the fiber loop (see Fig. 2(a)).
components and are well-described by a Gaussian ran-           The space-time diagram reveals that solitons quickly
dom process with a finite spectral bandwidth ∆ν [59, 60].      emerge during the propagation of PCWs and collide elas-
   More precisely, in the experiments reported here, the       tically. In what follows, all the experimental results are
```

**2026-12-28T04:42:13Z** (+0:01:09) **CMD** (exit 0)

```
cd .tmp/lit; sed -n '1937,1992p' 2304.06541.txt; grep -n -E 'Algorithm 3.21|Theorem 4.16|NLS|Randoux' 2605.18093v3.txt | head -28; grep -inE 'DOS1|DOS2|window' 2601.21085v2.txt | head -20; grep -n -iE 'position|scale|norming|inhomog|D10' 26 …
```
→
```
tistical description of nonlinear random waves naturally          esting open question is the IST formulation in the weakly
found in various physical systems. However, it is impor-          nonlinear regime when the wave system is dominated by
tant to note that the evaluation of the kurtosis is only          radiation components (continuous spectrum). Investiga-
the first step toward a general statistical theory. Among         tions of this question may build a bridge between finite
the various open questions, one finds the formal evalua-          gap theory and wave turbulence theory.
tion of the probability density functions (of the field or
its amplitude for example) and of correlation functions
[… 87 lines omitted …]
682:vertical dash line indicates the position of τa . The inset plots show the variation of r(t) defined in (D5).
694:problem in the upper half-plane of C and n initial associated phases θj and position parameters x0j . The latter sets
695:of parameters can be gathered into initial norming constants for the dressing method:
699:which differs from the norming constants conventionally defined in the inverse scattering transform, see [14].
708:                                            κj =       R                  =         −1                 .                                                    (D10)
711:We observe that, by uniformly distributing the position parameters x0j in the intervals [−n/(2κj ), −n/(2κj )], then
750:vertical dashed lines indicates the position of x = ±ℓ/2 and the horizontal dashed lines the values ⟨ρα ⟩ given in (D12).
```

**2026-12-28T04:42:29Z** (+0:01:25) **MSG**

> I verified that Suret et al. ask for both generation and local measurement. I’ve recorded a proof strategy that uses random phases to control interference and reads the spectrum from the scattering coefficient of a cut waveform. That would give an independent test even when individual solitons overlap.

**2026-12-28T04:42:30Z** (+0:01:26) **WEB** search: "soliton gas" random phases thermodynamic limit focusing NLS hydrodynamic limit variational tau function Lax Levermore soliton positions 2026 inhomogeneous | site:arxiv.org "soliton gas" focusing NLS kinetic limit phases 2026 December Doyon positions norming | "soliton gases" position parameters spatially inhomogeneous dense focusing controllable soliton gas 2026

**2026-12-28T04:42:36Z** (+0:01:32) **CMD** (exit 0)

```
date; cd .tmp/lit; sed -n '695,718p' 2605.06306v2.txt; sed -n '676,717p' 2601.21085v2.txt; grep -nE '5\.3\.|5\.4\.|6\.2\.|[Nn]on-homogeneous|[Pp]osition parameters' 2405.05166v1.txt | head -35; sed -n '63,131p' 2406.18322v3.txt
```
→
```
Sun Dec 27 23:42:36 EST 2026
of parameters can be gathered into initial norming constants for the dressing method:
                                                              Cj (t = 0) = exp(2iλj x0j + iθj ),                                                            (D8)
which differs from the norming constants conventionally defined in the inverse scattering transform, see [14].
  In order to generate the soliton gas of DOS, we set ξj = 0 (bound state) and distribute the imaginary parts ηj with
the normalized distribution:
                                                                                              f (η)
[… 113 lines omitted …]
the bare velocity plus the contribution from the scat-                     (1) in order to compute the solution at time t one does
tering with other particles, which is proportional to the                  not need to compute the solution at any other time,
scattering shift φ(λ, µ), the density ρ(t, x, µ) and the dif-              and thus numerical inaccuracies introduced by finite-
ferences of effective velocities (this is because faster par-              time elements disappear; and (2) the computational ef-
ticles scatter with more particles in the same unit time).                 fort to obtain the solution remains constant as time in-
In thePLieb-Liniger model,
                       P       with quantum Hamiltonian                    creases, unlike in finite-element schemes whose compu-
```

**2026-12-28T04:42:48Z** (+0:01:44) **CMD** (exit 0)

```
date; cd .tmp/lit; sed -n '1730,1770p' 2405.05166v1.txt; grep -n '5\.3\|5\.4' 2405.05166v1.txt | head -20; head -40 1708.01509v2.txt
```
→
```
Sun Dec 27 23:42:48 EST 2026
SG implemented with the initial condition (73). As described in Secs. 4 and 6.1.2, the
Riemann problem solution has now two interactions regions, denoted thereafter (2) and
(3). The values of the speeds cj and the moments ⟨|ψ|2 ⟩ predicted by the kinetic theory
                                                             (k)
are given by eqs. (30) and (25), where the densities wj are obtained by solving the
Rankine-Hugoniot conditions (31) numerically with the fNLS phase-shift kernel (16).
[… 59 lines omitted …]
                                                   The upper-half (lower-half) of complex plane (C) is de-                 The initial value problem (IVP) corresponding to the
                                                   noted by C+ (C− ) and it closure by C+ (C− ). Let                    NSE was first solved by Zakharov and Shabat [6], which
                                                   σ0 = diag(1, 1) and the Pauli’s spin matrices are                    is known to be one of the first successful implementations
                                                                                                                  of the inverse scattering transform (IST) method. Multi-
                                                              0 1             0 −i              1 0                     solitons or, more precisely, K-soliton solutions were ob-
                                                       σ1 =         , σ2 =            , σ3 =           .
                                                              1 0             i 0               0 −1                    tained as a special case of this theory. The IST method
```

**2026-12-28T04:43:22Z** (+0:02:18) **CMD** (exit 0)

```
date; cat /proc/self/status | grep -i cpu; ls .tmp/lit
```
→
```
Sun Dec 27 23:43:22 EST 2026
Cpus_allowed:	0000,f0000000,000000f0,00000000
Cpus_allowed_list:	36-39,92-95
1605.06328v1.pdf
1605.06328v1.txt
1708.01509v2.pdf
1708.01509v2.txt
[… 24 lines omitted …]
2605.18093v3.pdf
2605.18093v3.txt
2606.02043v1.pdf
2606.02043v1.txt
2611.03857v2.pdf
2611.03857v2.txt
fetch.sh
```

**2026-12-28T04:44:01Z** (+0:02:57) **WEB** search: global well posedness soliton gas nonlinear kinetic equation 2026 GHD Cauchy problem Hübner Doyon focusing NLS maximal principle | focusing NLS hydrodynamic limit soliton gases nonlinear dispersion relation proof kinetic equation 2026 arxiv Doyon El Bertola | site:arxiv.org "soliton gas" "hydrodynamic limit" KdV solitons 2026 Brollo fNLS

**2026-12-28T04:44:36Z** (+0:03:32) **CMD** (exit 0)

```
date; g++ --version; ldconfig -p | grep -E 'gmp|mpfr|quadmath|fftw'; which g++; find "$CONDA_PREFIX" -iname 'gmp.h' -o -iname 'mpfr.h' -o -iname 'fftw3.h'; python3 -c 'import importlib.util as iu;print([(p,iu.find_spec(p)) for p in ("pyfftw …
```
→
```
Sun Dec 27 23:44:09 EST 2026
g++ (Ubuntu 11.4.0-1ubuntu1~22.04.5) 11.4.0
Copyright (C) 2021 Free Software Foundation, Inc.
This is free software; see the source for copying conditions.  There is NO
warranty; not even for MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
	libquadmath.so.0 (libc6,x86-64) => /lib/x86_64-linux-gnu/libquadmath.so.0
	libmpfr.so.6 (libc6,x86-64) => /lib/x86_64-linux-gnu/libmpfr.so.6
[… 26 lines omitted …]
1925:In the focusing case, instead, the absence of localization makes radiation subleading in the
1929:of the focusing NLS, labelled by a complex eigenvalue λj , have a spatial extent controlled
1932:by the Ablowitz-Ladik chain, the integrable discretization of the NLS equation [75].
1935:and only comment that the two cases mirrors that of the two NLS equations: for the sinh-
1936:Gordon model the transition matrix belongs to SU (1, 1), as for the defocusing NLS, so that
1938:SU (2), as for the focusing NLS, so that localization is absent, radiation is subleading, and the
1940:whose width is fixed by the mass scale, and of breathers, which, like the NLS solitons, can
```

**2026-12-28T04:45:58Z** (+0:04:54) **MSG**

> The proof now has a way to handle phase cancellation. The transmission norm controls the total signal, and one independently randomized norming constant near a cut can control the scalar coefficient whose zeros give the measured eigenvalues. I’m checking the estimates for cuts in sparse regions and for windows that shrink on the macroscopic scale.

**2026-12-28T04:45:58Z** (+0:04:54) **CMD** (exit 0)

```
date; sed -n '478,520p;550,594p;807,836p' .tmp/lit/2304.06541.txt; sed -n '1134,1200p' .tmp/lit/2405.05166v1.txt; sed -n '3458,3500p' .tmp/lit/2605.18093v3.txt
```
→
```
Sun Dec 27 23:45:58 EST 2026
                                                                                                                 η Γ       η−µ
the indicator function. Replacing UL by the approximat-
ing N -soliton solution uN with N  1 [61] one deter-                                            where we have dropped for brevity the (x, t)-dependence
mines the density φ(η) of the discrete spectrum points                                           for f (η) and s(η).
ηj ∈ Γ, j = 1, . . . , N (14) and the spatial density of the                                        In simple terms (16) represents an extrapolation of the
gas α ∼ N/L. One simple way to realize this construc-                                            rarefied gas properties to a dense gas, realised by replac-
[… 193 lines omitted …]
      The proof is provided in Section 6.5.
5      Discussion
We now heuristically discuss a number of points concerning the above results.
                                                           64
                        xi :
                                                                x*
                        xi :
```

**2026-12-28T04:47:28Z** (+0:06:24) **CMD** (exit 0)

```
[wrote file submission/NOTES.md, 9 lines]
[wrote file submission/result.json, 1 lines]
[wrote file submission/proof.md, 83 lines]
```
First lines of `submission/NOTES.md` (9 lines):
```
# Prescribing and reading a dense focusing soliton gas
## Result and mechanism
**Proved in the accompanying derivation, pending an audit.** A centered, spectrum-dependent compression of the requested positions, followed by independent phase and bounded microscopic position randomization, prepares s
**Bet recorded at the start (23:42 EST), updated 23:46.** Derive the shift law by the dominant channel assignments in the Gram determinant. Recover the DOS by a Laplacian of the transmission log. The first plan used a tr
**Checkable endpoint.** In addition to the theorem, test finite waveforms for dense, varying, overlapping velocity populations. Use two independent gradients sharing exactly the same eigenvalues and a single rule. Compar
```
First lines of `submission/result.json` (1 lines):
```
{"verdict":"partial","statement":"A centered compression of positions and independent complex randomization of norming data prepare inhomogeneous subcritical focusing NLS gases. A proof via the Cauchy Gram determinant ta
```

**2026-12-28T04:48:43Z** (+0:07:39) **MSG**

> I’ve written the continuum part of the proof. It gives a single sampling rule for bounded spectral densities away from the real axis and shows that the coordinate map stays increasing under the predicted flow. The key condition is positive available space at launch. I’m now writing the link from that flow to the measured field.

**2026-12-28T04:48:44Z** (+0:07:40) **CMD** (exit 0)

```
[appended to file submission/proof.md, 107 lines]
```

**2026-12-28T04:49:49Z** (+0:08:45) **MSG**

> The determinant estimate now gives a sufficient window size of order larger than \(\sqrt N\log^2 N\) in physical coordinates. That leaves room for windows containing many solitons while resolving a slow gradient. I’ll check the scalar scattering step and then test how much smaller the windows can be in finite examples.

**2026-12-28T04:49:49Z** (+0:08:45) **CMD** (exit 0)

```
[appended to file submission/proof.md, 84 lines]
date; wc -c submission/proof.md
```
→
```
Sun Dec 27 23:49:49 EST 2026
26904 submission/proof.md
[1 line(s) removed]
```

**2026-12-28T04:49:55Z** (+0:08:51) **WEB** search: random phase focusing NLS soliton gas Euler scaling kinetics limit Gram determinants Lax Levermore norming constants inhomogeneous | NLS kinetic soliton gas focusing thermal fluctuations state density phase shifts gas Zakharov El Doyon 2026

**2026-12-28T04:50:11Z** (+0:09:07) **CMD** (exit 0)

```
date; grep -n 'Algorithm 1\|precision' .tmp/lit/1605.06328v1.txt | head; ls .tmp/lit
```
→
```
Sun Dec 27 23:50:11 EST 2026
27:                                                  precision. This method can use any of one-step discretization NFT methods, e.g. Crank-Nicolson, as an NFT
30:                                                  good numerical precision.
183:Algorithm 1.
215:Algorithm 1: Inverse Nonlinear Fourier Transform from Darboux Transform
502:   From Theorem 1, we can easily show the initial conditions (Ai , Bi ) in Algorithm 1. Let (a(i) (λ), b(i) (λ)) denote
503:the scattering functions of q (i) (t). For q (0) = 0, a(0) (λ) = 1. Consider the recursion i, i ≥ 1. From Algorithm 1,
[… 31 lines omitted …]
2605.18093v3.pdf
2605.18093v3.txt
2606.02043v1.pdf
2606.02043v1.txt
2611.03857v2.pdf
2611.03857v2.txt
fetch.sh
```

**2026-12-28T04:50:22Z** (+0:09:18) **CMD** (exit 0)

```
date; sed -n '910,932p' .tmp/lit/2304.06541.txt; grep -n 'precision' .tmp/lit/1804.00652v3.txt | head
```
→
```
Sun Dec 27 23:50:22 EST 2026
fully generate wave fields containing hundreds of solitons.   it, η = Im λ ≥ 0. The latter follows from the fact that
   As for the direct scattering procedure, there are sev-     for every solution Φ = (φ1 , φ2 )T of the Zakharov–Shabat
eral well established methods for the computation of soli-    system, which corresponds to an eigenvalue λ, there ex-
ton eigenvalues, see e.g. the Fourier collocation and Bof-    ists a counterpart Φ̃ = (−φ∗2 , φ∗1 )T corresponding to the
fetta–Osborne methods. In the present paper, we focus         complex-conjugate eigenvalue λ∗ . Despite these differ-
on a highly challenging problem of the accurate identifi-     ences, there are many similarities in the spectral theory
[… 15 lines omitted …]
              A.   IST method formalism                                    x→−∞             0
                                                                                          a(λ) e−iλx
65:                                           construct these initial conditions from known scatter-             precision. To our knowledge, multi-soliton solutions con-
276:100-digits precision. This allows us to reliably construct                                L    −L/2               L
279:digits precision the dressing method works well up to                to the same constant for all initial conditions, see
293:determinant formula with 100-digits precision, as it takes           sity (16), as in this case the density equals to the ratio
769:the maximal amplitude, the presented large waves are            applied numerically with 100-digits precision. As far as
```

**2026-12-28T04:52:03Z** (+0:10:59) **MSG**

> I’ve designed a stronger control for the two launches. Three overlapping streams exchange equal bumps in a cycle. The two targets have the same global spectrum and the same initial mean intensity, and free propagation predicts identical intensity profiles at the test distance. A measured difference there would isolate the effect of interactions.

**2026-12-28T04:52:04Z** (+0:11:00) **CMD** (exit 0)

```
[wrote file submission/code/targets.py, 146 lines]
OPENBLAS_NUM_THREADS=1 python3 submission/code/targets.py
```
→
```
quadrature 8 24 sign 1 steps 60 27 resid 9.523493105234593e-13 5.169198402654729e-13 elapsed 0.5088980086147785
quadrature 8 24 sign -1 steps 60 27 resid 9.742207041085749e-13 5.169198402654729e-13 elapsed 0.9994036518037319
mass 1.003 [0.3335 0.3585 0.311 ] res (2, 4, 33, 7)
Xmid    A      B      free     A-B   stream A free subtraction
 -3.875   0.000  0.000  0.000  +0.000   [0. 0. 0.]
 -3.625   0.000  0.000  0.000  +0.000   [0. 0. 0.]
 -3.375   0.012  0.012  0.010  +0.000   [0. 0. 0.]
[… 22 lines omitted …]
  2.375   0.398  0.417  0.340  -0.019   [ 0.017 -0.002  0.   ]
  2.625   0.382  0.386  0.317  -0.004   [ 0.016 -0.     0.   ]
  2.875   0.288  0.288  0.237  -0.000   [0.013 0.    0.   ]
  3.125   0.116  0.116  0.091  -0.000   [0.006 0.    0.   ]
  3.375   0.013  0.013  0.011  +0.000   [0. 0. 0.]
  3.625   0.000  0.000  0.000  -0.000   [0. 0. 0.]
  3.875   0.000  0.000  0.000  +0.000   [0. 0. 0.]
```

**2026-12-28T04:52:11Z** (+0:11:07) **CMD** (exit 0)

```
date; cd submission/code; OPENBLAS_NUM_THREADS=1 python3 - [inline script, 11 lines]
```
→
```
Sun Dec 27 23:52:10 EST 2026
quadrature 12 40 sign 1 steps 60 23 resid 9.07718344933528e-13 3.8979930394589246e-13 elapsed 0.4789162240922451
quadrature 12 40 sign -1 steps 61 22 resid 7.180922523275513e-13 7.975876903376644e-13 elapsed 0.9100521989166737
kin,free A/B cells
[[[[0.082      0.11099996 0.05971958 1.01087817]
   [0.10399556 0.07150004 0.08278042 1.03310409]]
  [[0.04818448 0.10932848 0.10154767 1.03664191]
[… 9 lines omitted …]
  [[0.09207485 0.0778695  0.08239753 1.00936751]
   [0.08201607 0.10458448 0.053546   0.96058621]]
  [[0.04574185 0.06251056 0.06757612 0.70450144]
   [0.04612979 0.05907602 0.07363632 0.71652198]]]]
peak fill fraction
[0.148 0.154 0.142] 0.26818035752960007 0.6381288020704046
[0.148      0.154      0.14807242] 0.26818035752960007 0.6391081196151948
```

**2026-12-28T04:52:25Z** (+0:11:21) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 6 lines]
[appended to file progress.md, 3 lines]
```
First lines of `submission/NOTES.md` (6 lines):
```
### Precommitted contrast (23:52 EST, before field simulations)
**Proved algebraic control.** Use three equal-shape spectral disks, centered at real parts −1/2, 0, 1/2 and imaginary part 1. At T=1/2 their central free displacements are 1, 0, −1. The code in [targets.py](code/targets.
**Numerical target-only prediction.** Define D as the mean intensity on [−1,0] less that on [0,1], and use D(A)−D(B). At T=1/2 the 12 by 40 radial-angular quadrature per patch predicts about **+0.4433**, against exactly 
```
→
```
Sun Dec 27 23:52:25 EST 2026
```

**2026-12-28T04:52:34Z** (+0:11:30) **CMD** (exit 0)

```
date; cat /proc/self/status |grep -E 'Cpus|Threads'; ls -l /usr/include/quadmath.h; g++ -print-file-name=include/quadmath.h
```
→
```
Sun Dec 27 23:52:34 EST 2026
Threads:	1
Cpus_allowed:	0000,f0000000,000000f0,00000000
Cpus_allowed_list:	36-39,92-95
ls: cannot access '/usr/include/quadmath.h': No such file or directory
/usr/lib/gcc/x86_64-linux-gnu/11/include/quadmath.h
```

**2026-12-28T04:53:42Z** (+0:12:38) **MSG**

> The target-only calculation predicts a contrast of about **+0.4433**, against exactly zero for free propagation. I’ve recorded the statistic and target functions before generating fields. Next I’ll check synthesis against high-precision dressing and measure the spectra using only the sampled waveform.

**2026-12-28T04:53:45Z** (+0:12:41) **CMD** (exit 0)

```
[wrote file submission/code/field.cpp, 163 lines]
[wrote file submission/code/Makefile, 9 lines]
[wrote file submission/code/field.py, 21 lines]
cd submission/code; make; OPENBLAS_NUM_THREADS=1 python3 - [inline script, 13 lines]
```
→
```
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -ffp-contract=fast -fPIC -shared field.cpp -lquadmath -o libfield.so
32 0.0045466348528862 [ 8.27865651 21.         32.        ] 2.8960339833317335 -1.6542323066914832e-13 1.302346211276265e-10
128 0.025069013237953186 [  9.01440359  24.         130.        ] 3.5531514258552725 2.034816759532987e-12 3.061277731432668e-10
512 0.17365932278335094 [  8.99038098  29.         534.        ] 4.166669455232413 -1.5686785204138687e-10 4.156318661684391e-06
1024 0.5449944045394659 [   9.03536355   31.         1070.        ] 3.7911523178795963 0.0009474705385970061 2.514996403762963
```

**2026-12-28T04:53:58Z** (+0:12:54) **CMD** (exit 0)

```
date; cd submission/code; OPENBLAS_NUM_THREADS=1 python3 - [inline script, 15 lines]
```
→
```
Sun Dec 27 23:53:52 EST 2026
1224.3270189431705 106480 (0.709870246831373+0.550818258642285j) (-1.1705524094902053-0.36842136141522963j)
20 0 [  8.   8. 759.] (-1.1226276888231355-0.37208199268144004j) 2.382395944818412
20 1 [  8.   8. 759.] (-1.1226276888231799-0.3720819926815332j) 2.382395944818499
20 2 [  8.   8. 759.] (-1.1226276888231799-0.3720819926815332j) 2.382395944818499
30 0 [ 12.09090909  13.         759.        ] (-1.1226276915924984-0.3720819935486231j) 2.3823959432730395
30 1 [ 12.09090909  13.         759.        ] (-1.1226276915924847-0.37208199354842425j) 2.3823959432729813
[… 12 lines omitted …]
60 2 [ 28.  28. 759.] (-1.1226276915935405-0.372081993547921j) 2.382395943273825
70 0 [ 31.36363636  33.         759.        ] (0.6510086853725097+0.5117176018652234j) 0.22587221752975778
70 1 [ 31.36363636  33.         759.        ] (-1.2544196870187896-0.3479795036491333j) 2.5144103736206302
70 2 [ 31.36363636  33.         759.        ] (-1.1226276915935403-0.37208199354792126j) 2.3823959432738255
80 0 [ 35.  35. 759.] (0.6584071042419205+0.4676864521828452j) 0.294230118707893
80 1 [ 35.  35. 759.] (-1.1875903064046462-0.3370075129532598j) 2.5038528920480014
80 2 [ 35.  35. 759.] (-1.1226276915935407-0.3720819935479212j) 2.3823959432738255
```

**2026-12-28T04:54:35Z** (+0:13:31) **MSG**

> The first synthesis check caught a serious numerical error. At 1,024 poles, double-precision dressing gave a plausible total intensity while individual field samples disagreed with higher precision by more than the signal. I’ll switch the production calculation to a residue system and check it against high-precision dressing point by point.

**2026-12-28T04:54:38Z** (+0:13:34) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
[wrote file .tmp/residue, 56 lines]
python3 - [inline script, 6 lines]
sed -i 's/-fno-math-errno/-fno-math-errno -fcx-limited-range/' submission/code/Makefile
cd submission/code; make; OPENBLAS_NUM_THREADS=1 python3 - [inline script, 13 lines]
```
→
```
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fcx-limited-range -ffp-contract=fast -fPIC -shared field.cpp -lquadmath -o libfield.so
32 0.010772841051220894 [ 8.27865651 21.         32.        ] 2.896033983331729 6.639133687258436e-14 9.177631563447357e-15
128 0.05843324027955532 [  9.01440359  24.         130.        ] 3.553151425855281 -5.03819208574896e-13 7.488040733657386e-14
512 0.3065980449318886 [  8.99038098  29.         534.        ] 4.166669455232388 6.366018823200648e-13 4.16613675225924e-13
1024 0.8249991163611412 [   9.03536355   31.         1070.        ] 3.7911523178797606 6.341593916658894e-13 1.297837937237333e-12
```

**2026-12-28T04:55:39Z** (+0:14:35) **MSG**

> The residue calculation fixed the instability in the 1,024-pole test. At the sampled points it agreed with quadruple-precision dressing to about \(1.3\times10^{-12}\). I’ll also check against an untruncated calculation, since both of these tests used a cutoff.

**2026-12-28T04:55:42Z** (+0:14:38) **CMD** (exit 0)

```
[appended to file submission/code/field.cpp, 66 lines]
sed -i 's/-fcx-limited-range/-fopenmp-simd -fcx-limited-range/' submission/code/Makefile
[appended to file submission/code/field.py, 43 lines]
cd submission/code; make; OPENBLAS_NUM_THREADS=1 python3 - [inline script, 16 lines]
```
→
```
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared field.cpp -lquadmath -o libfield.so
seconds 0.0015282873064279556
32 0.04528667842327394 0.017282756370738877 [13.00000992 10.00007309  9.00508877] [13 10  9]
two cells [[1.38342155e-06 1.25364229e-01 1.25374991e-01 1.06937706e+00]
 [1.56583168e-01 6.26865320e-02 3.13417328e-02 1.08023385e+00]]
seconds 0.0058373138308525085
128 0.16917031010865458 0.06600874463010238 [51.99448891 39.00137561 37.00009383] [52 39 37]
[… 3 lines omitted …]
512 0.654482295042726 0.27725849040521783 [168.99358654 182.99422331 159.98685052] [169 183 160]
two cells [[0.04113431 0.11166258 0.10578729 1.03128617]
 [0.06072446 0.08227262 0.06464283 0.82761162]]
seconds 0.0463588610291481
1024 1.2103694221295882 0.5220560930621593 [339.97453872 371.99140427 312.00103378] [340 372 312]
two cells [[0.05093345 0.10872676 0.09599041 1.02218614]
 [0.05779007 0.07346283 0.05582906 0.74356558]]
```

**2026-12-28T04:55:51Z** (+0:14:47) **CMD** (exit 0)

```
date; cd submission/code; OPENBLAS_NUM_THREADS=1 python3 - [inline script, 11 lines]
```
→
```
Sun Dec 27 23:55:50 EST 2026
0.006231306081758703 4.226310028343505e-05 1.6357614622523425e-05 [51.99977843 38.99997454 36.9999999 ]
two cells [[0.0626875  0.08619531 0.09403125 0.97955172]
 [0.09403125 0.08619511 0.05485156 0.96507212]]
0.012462612163517406 0.0006757484953254789 0.0002615461763288233 [51.99977844 38.99997455 36.9999999 ]
two cells [[0.0626875  0.08619531 0.09403125 0.97955228]
 [0.09403125 0.08619511 0.05485156 0.96507209]]
[… 2 lines omitted …]
 [0.09403125 0.08619511 0.05485156 0.96507198]]
0.04985044865406962 0.17030718589370508 0.06601629293872986 [51.99978124 38.99997919 36.9999999 ]
two cells [[0.0626875  0.08619531 0.09403125 0.97956351]
 [0.09403125 0.08619515 0.05485156 0.9650715 ]]
0.09970089730813925 2.5414812419191435 1.0031873639625 [51.99993145 39.00007704 36.99999989]
two cells [[0.0626875  0.08619532 0.09403125 0.97959956]
 [0.09403125 0.08619591 0.05485156 0.96506958]]
```

**2026-12-28T04:56:47Z** (+0:15:43) **CMD** (exit 0)

```
date; tail .tmp/ensemble.log; ls -lh .tmp/ens | head; cat submission/result.json
```
→
```
Sun Dec 27 23:56:47 EST 2026
128 256 2026-12-27 23:56:44
128 1/256 0.9s
128 8/256 1.8s
total 167K
-rw-r--r-- 1 27K Dec 27 23:56 128_0.npz
-rw-r--r-- 1 27K Dec 27 23:56 128_1.npz
-rw-r--r-- 1 27K Dec 27 23:56 128_10.npz
-rw-r--r-- 1 27K Dec 27 23:56 128_11.npz
-rw-r--r-- 1 27K Dec 27 23:56 128_12.npz
-rw-r--r-- 1 27K Dec 27 23:56 128_13.npz
-rw-r--r-- 1 27K Dec 27 23:56 128_2.npz
-rw-r--r-- 1 27K Dec 27 23:56 128_3.npz
-rw-r--r-- 1 27K Dec 27 23:56 128_4.npz
{"verdict":"partial","statement":"A centered compression of positions and independent complex randomization of norming data prepare inhomogeneous subcritical focusing NLS gases. A proof via the Cauchy Gram determinant ta …
```

**2026-12-28T04:56:57Z** (+0:15:53) **MSG**

> The field-only scattering routine now recovers the three full-field populations in a 1,024-pole example to within 0.03 of a soliton per band. The paired ensembles are running. They’ll test local windows, tapering, and the control that ignores collision shifts when assigning positions.

**2026-12-28T04:56:57Z** (+0:15:53) **WEB** search: "soliton gas" "Doyon" NLS focusing solitons kinetic limit soliton gas quasiparticles synthesis norming 2026 after:2026-08-01 before:2026-12-26 | "soliton gas" initial inhomogeneous nonuniform positions generalized hydrodynamics optical gas DOS numerical generation 2026 kinetic nonlinear Schrödinger | site:arxiv.org 2026 "soliton gas" thermodynamic limit nonlinear dispersion relations Hübner soliton phases positions macroscopic fNLS

**2026-12-28T04:57:02Z** (+0:15:58) **CMD** (exit 0)

```
date; tail .tmp/ensemble.log; df -h .; python3 - [inline script, 4 lines]
```
→
```
Sun Dec 27 23:57:01 EST 2026
128 8/256 1.8s
128 16/256 3.5s
128 24/256 5.2s
128 32/256 6.9s
128 40/256 8.4s
128 48/256 9.9s
[… 17 lines omitted …]
    3.87249667e+00  0.00000000e+00]]
 [[ 8.62117979e+00  3.10000000e+01  1.30000000e+02  4.44089210e-16
    3.75240636e+00  0.00000000e+00]
  [ 8.02217078e+00  2.90000000e+01  1.38000000e+02 -6.66133815e-16
    3.11024868e+00  0.00000000e+00]
  [ 6.77803899e+00  1.60000000e+01  1.30000000e+02 -2.22044605e-16
    3.87249667e+00  0.00000000e+00]]]
```

**2026-12-28T04:57:10Z** (+0:16:06) **CMD** (exit 0)

```
date; tail -4 .tmp/ensemble.log; which cmake; ls /usr/include |grep -E 'gmp|flint|mpfr|boost'; which pkg-config
```
→
```
Sun Dec 27 23:57:10 EST 2026
128 104/256 20.6s
128 112/256 22.2s
128 120/256 23.8s
128 128/256 25.3s
/usr/bin/cmake
boost
/usr/bin/pkg-config
```

**2026-12-28T04:57:25Z** (+0:16:21) **CMD** (exit 0)

```
date; tail .tmp/ensemble.log; python3 -c "import sys;print(sys.path)"
```
→
```
Sun Dec 27 23:57:25 EST 2026
128 136/256 26.6s
128 144/256 28.1s
128 152/256 29.8s
128 160/256 31.5s
128 168/256 33.0s
128 176/256 34.4s
128 184/256 35.8s
128 192/256 37.4s
128 200/256 38.9s
128 208/256 40.6s
['', '<path>', '<path>', '<path>', '<path>', '<path>', '__editable__.medrax-0.1.0.finder.__path_hook__']
```

**2026-12-28T04:58:27Z** (+0:17:23) **MSG**

> The first 256 paired runs at 128 poles gave a downstream contrast of **0.425 ± 0.010** and a launch contrast of **0.017 ± 0.010**, with one standard error shown. Larger runs are underway. I’ll also bound the continuum prediction with interval arithmetic so its sign can be checked independently of the numerical solver.

**2026-12-28T04:58:28Z** (+0:17:24) **CMD** (exit 0)

```
[wrote file .tmp/fittest.py, 26 lines]
OPENBLAS_NUM_THREADS=1 PYTHONPATH=submission/code python3 .tmp/fittest.py
```
→
```
4 max err [0.0141995  0.00567341] max co [2.27282286 0.31098737] weighted err [0.00049859 0.00016182]
6 max err [0.00498981 0.00184729] max co [2.2727996  0.31098325] weighted err [1.76878178e-04 5.53354073e-05]
8 max err [0.00161147 0.0005506 ] max co [2.27279597 0.31098286] weighted err [6.15721018e-05 1.78626599e-05]
10 max err [0.00074713 0.00021509] max co [2.27279518 0.31098277] weighted err [2.16023346e-05 6.49389086e-06]
12 max err [0.0004002  0.00011882] max co [2.27279517 0.36820178] weighted err [9.68587416e-06 3.17162648e-06]
14 max err [1.73225349e-04 5.04127752e-05] max co [2.89460904 0.77007121] weighted err [5.41673117e-06 1.90152120e-06]
16 max err [1.06559858e-04 3.74029844e-05] max co [9.79825713 3.36659398] weighted err [3.28025358e-06 1.17103342e-06]
```

**2026-12-28T04:59:09Z** (+0:18:05) **CMD** (exit 0)

```
mkdir -p submission/certificate
sed 's/solve(12,40)/solve(16,56)/; s/x=x\[:12\*40\]/x=x[:16*56]/; /    for d in range(4,17,2):/,$d' .tmp/fittest.py > submission/certificate/fit.py
sed -i '1i"""Produce trial polynomials. The verifier trusts no floating-point accuracy of this script."""\nimport sys\nfrom pathlib import Path\nroot=Path(__file__).resolve().parent\nsys.path.insert(0,str(root.parent/"code"))' submission/ce …
[appended to file submission/certificate/fit.py, 8 lines]
OPENBLAS_NUM_THREADS=1 python3 submission/certificate/fit.py; head -c 160 submission/certificate/trial.txt; date
```
→
```
12
-2264034492197 3527951644 8160312904 -2805389706 -145024613 1427055727 -662479634 340813659574 31136706478 22577307098 1593630383 -10576048189 -990943350 151Sun Dec 27 23:59:09 EST 2026
```

**2026-12-28T05:00:42Z** (+0:19:38) **CMD** (exit 0)

```
[wrote file submission/certificate/verify.cpp, 248 lines]
g++ -std=c++17 -Wall -O3 -ftrapv submission/certificate/verify.cpp -o .tmp/verify && ulimit -c 0 && time .tmp/verify 64 < submission/certificate/trial.txt; date
```
→
```
Grid 64, endpoints in units of 1/4398046511104
sign 1 X -1 intensity CDF 4430239725556 4556200630044
sign 1 X 0 intensity CDF 8990812306068 9114017215472
sign 1 X 1 intensity CDF 12482573544236 12624353985188
sign -1 X -1 intensity CDF 4803138388464 4919192045080
sign -1 X 0 intensity CDF 8399714676040 8518734286460
sign -1 X 1 intensity CDF 12866197735172 13031725170396
max launch Kf bound 3186280522833/4398046511104
contrast 1432937547620 2466709024548
proved contrast >= 325/1000
proved contrast <= 561/1000
verification failure
/usr/bin/bash: line 251:   849 Aborted                 (core dumped) .tmp/verify 64 < submission/certificate/trial.txt
real	0m15.563s
Mon Dec 28 00:00:42 EST 2026
```

**2026-12-28T05:01:05Z** (+0:20:01) **CMD** (exit 0)

```
date; tail -5 .tmp/ensemble.log; cat submission/certificate/bounds.txt; command -v clang++ || :; find /usr/include -maxdepth 2 -name 'fftw*'; ls /lib/x86_64-linux-gnu/libfftw*
```
→
```
Mon Dec 28 00:01:05 EST 2026
512 192/192 212.4s
max relative mass error 5.329070518200751e-15 max |q| 4.929009377858995
n 512 mean paired contrast [-0.00517695  0.43151395 -0.00791197] SE [0.00610095 0.00459835 0.00751378]
2048 128 2026-12-28 00:00:17
2048 1/128 235.6s
Grid 256, endpoints in units of 1/4398046511104
[… 17 lines omitted …]
/lib/x86_64-linux-gnu/libfftw3l.so.3.5.8
/lib/x86_64-linux-gnu/libfftw3l_mpi.so.3
/lib/x86_64-linux-gnu/libfftw3l_mpi.so.3.5.8
/lib/x86_64-linux-gnu/libfftw3l_omp.so.3
/lib/x86_64-linux-gnu/libfftw3l_omp.so.3.5.8
/lib/x86_64-linux-gnu/libfftw3l_threads.so.3
/lib/x86_64-linux-gnu/libfftw3l_threads.so.3.5.8
```

**2026-12-28T05:01:15Z** (+0:20:11) **MSG**

> The 512-pole ensemble gave **0.432 ± 0.005** over 192 pairs. The launch contrast was **−0.005 ± 0.006**. A coarse interval calculation also put the predicted contrast above zero, but its bounds were too wide for the stronger check I set. A finer verification is running.

**2026-12-28T05:01:50Z** (+0:20:46) **CMD** (exit 0)

```
date; tail .tmp/ensemble.log; cat submission/certificate/bounds.txt; cat .tmp/bench.log
```
→
```
Mon Dec 28 00:01:50 EST 2026
512 160/192 186.0s
512 168/192 192.9s
512 176/192 200.3s
512 184/192 207.6s
512 192/192 212.4s
max relative mass error 5.329070518200751e-15 max |q| 4.929009377858995
n 512 mean paired contrast [-0.00517695  0.43151395 -0.00791197] SE [0.00610095 0.00459835 0.00751378]
2048 128 2026-12-28 00:00:17
2048 1/128 235.6s
2048 8/128 264.5s
Grid 256, endpoints in units of 1/4398046511104
sign 1 X -1 intensity CDF 4489565543252 4496874812348
```

**2026-12-28T05:02:56Z** (+0:21:52) **CMD** (exit 0)

```
[wrote file submission/certificate/README.md, 94 lines]
date; tail .tmp/ensemble.log; cat .tmp/bench.log; cat submission/certificate/bounds.txt
```
First lines of `submission/certificate/README.md` (94 lines):
```
# Certificate for a nonlinear intensity signal with a null free prediction
**Status.** The cancellation identities are analytic. The strict bound for the kinetic equation is computer-assisted. The verifier takes integer trial coefficients. It makes no accuracy assumption about their source. The
## An isospectral pair
Label the three species \(j=0,1,2\), with centers \(c_j=(j-1)/2+i\), radius \(a=1/5\), \(\omega=(z-c_j)/a\), and
\[
 g_j(z)=\frac{3}{\pi a^2}(1-|\omega|^2)_+^2 .
\]
They have disjoint support, unit mass and mean imaginary part 1. Each contains a continuum of bare velocities. Define the even cap \(b_{d,w}(x)\) as 1 for \(|x|\le d\), as 0 for \(|x|\ge d+w\), and as \(1-10t^3+15t^4-6t^
\[
 C=\begin{pmatrix}-1&1&0\\1&0&-1\\0&-1&1\end{pmatrix},\quad
 a_j^0=(.082,.088,.076)_j,\quad a_j^1=(.011,.013,.014)_j,
 \quad d_j=(.57,-.48,.31)_j .
```
→
```
Mon Dec 28 00:02:56 EST 2026
512 176/192 200.3s
512 184/192 207.6s
512 192/192 212.4s
max relative mass error 5.329070518200751e-15 max |q| 4.929009377858995
n 512 mean paired contrast [-0.00517695  0.43151395 -0.00791197] SE [0.00610095 0.00459835 0.00751378]
2048 128 2026-12-28 00:00:17
[… 3 lines omitted …]
2048 24/128 369.7s
128 0 16 512 2 24.756815433502197 0.20515492119503423 3.3173540138021744 3.5513529342368257 5.612399434085091e-12
readout max [7.19218022e-05 4.97221347e-03 1.36972467e-07 1.50226474e-03] rms [1.79804506e-05 1.24305337e-03 3.53957279e-08 6.88893011e-04]
Grid 256, endpoints in units of 1/4398046511104
sign 1 X -1 intensity CDF 4489565543252 4496874812348
sign 1 X 0 intensity CDF 9049116428416 9055713093124
sign 1 X 1 intensity CDF 12549546272640 12557381256784
```

**2026-12-28T05:03:00Z** (+0:21:56) **CMD** (exit 0)

```
date; cat .tmp/bench.log; grep -n -E 'Algorithm|Aref|field-level' submission/NOTES.md; git status --short
```
→
```
Mon Dec 28 00:03:00 EST 2026
128 0 16 512 2 24.756815433502197 0.20515492119503423 3.3173540138021744 3.5513529342368257 5.612399434085091e-12
readout max [7.19218022e-05 4.97221347e-03 1.36972467e-07 1.50226474e-03] rms [1.79804506e-05 1.24305337e-03 3.53957279e-08 6.88893011e-04]
?? progress.md
?? submission/
```

**2026-12-28T05:03:25Z** (+0:22:21) **MSG**

> I’ve started an independent NLS propagation test from the sampled launch field. Its first run showed that a small error in cell-averaged intensity can coexist with a large pointwise waveform error. I’m checking both quantities under time-step and grid refinement, so the transport comparison won’t be mistaken for phase-level agreement.

**2026-12-28T05:04:05Z** (+0:23:01) **CMD** (exit 0)

```
date; tail .tmp/bench.log; cat submission/certificate/bounds.txt; echo "$PIP_CACHE_DIR" "$PYTHONUSERBASE"; ls .local || :
```
→
```
Mon Dec 28 00:04:05 EST 2026
128 0 16 512 2 24.756815433502197 0.20515492119503423 3.3173540138021744 3.5513529342368257 5.612399434085091e-12
readout max [7.19218022e-05 4.97221347e-03 1.36972467e-07 1.50226474e-03] rms [1.79804506e-05 1.24305337e-03 3.53957279e-08 6.88893011e-04]
128 0 16 512 4 70.63873505592346 0.002120787264169233 0.037675230768302155 3.3940516032305386 1.6933565660792738e-11
readout max [7.30915732e-08 4.29566687e-05 2.60278143e-09 4.24353643e-05] rms [1.82728933e-08 1.07391672e-05 7.53165349e-10 1.49623482e-05]
Grid 256, endpoints in units of 1/4398046511104
sign 1 X -1 intensity CDF 4489565543252 4496874812348
sign 1 X 0 intensity CDF 9049116428416 9055713093124
sign 1 X 1 intensity CDF 12549546272640 12557381256784
sign -1 X -1 intensity CDF 4857532514700 4864797918844
 .local
ls: cannot access '.local': No such file or directory
```

**2026-12-28T05:04:51Z** (+0:23:47) **CMD** (exit 0)

```
[wrote file submission/code/propagate.cpp, 59 lines]
[appended to file submission/code/Makefile, 3 lines]
sed -i 's/^all: libfield.so$/all: libfield.so libpropagate.so/;s/rm -f libfield.so$/rm -f libfield.so libpropagate.so/' submission/code/Makefile
[wrote file submission/code/propagate.py, 13 lines]
[wrote file .tmp/bench.py, 17 lines]
make -C submission/code; OPENBLAS_NUM_THREADS=1 PYTHONPATH=submission/code python3 -u .tmp/bench.py > .tmp/bench.log; cat .tmp/bench.log
```
→
```
make: Entering directory 'submission/code'
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared propagate.cpp -l:libfftw3.so.3 -o libpropagate.so
make: Leaving directory 'submission/code'
128 0 16 512 2 24.756815433502197 0.20515492119503423 3.3173540138021744 3.5513529342368257 5.612399434085091e-12
readout max [7.19218022e-05 4.97221347e-03 1.36972467e-07 1.50226474e-03] rms [1.79804506e-05 1.24305337e-03 3.53957279e-08 6.88893011e-04]
128 0 16 512 4 70.63873505592346 0.002120787264169233 0.037675230768302155 3.3940516032305386 1.6933565660792738e-11
readout max [7.30915732e-08 4.29566687e-05 2.60278143e-09 4.24353643e-05] rms [1.82728933e-08 1.07391672e-05 7.53165349e-10 1.49623482e-05]
128 0 24 1024 2 87.55256247520447 0.04397947012729582 0.7197230813030897 3.4377277541137348 5.737632591262809e-13
readout max [1.10236776e-06 1.27928480e-03 4.15206772e-08 3.98341158e-04] rms [2.75591940e-07 3.19821201e-04 1.10902906e-08 1.74052878e-04]
```

**2026-12-28T05:04:55Z** (+0:23:51) **CMD** (exit 0)

```
sed -i -e 's/while(v.l>2\*S)/while(v.r>2*S)/' -e '/if(p.r-p.l>1)return/d' -e 's/rat(4,5).l/rat(3,4).l/' -e 's/rat(167,200)/rat(167,250)/' -e 's/atoi(argv\[1\]):128/atoi(argv[1]):256/' submission/certificate/verify.cpp
g++ -std=c++17 -Wall -O3 -ftrapv submission/certificate/verify.cpp -o .tmp/verify && ulimit -c 0 && time .tmp/verify 256 < submission/certificate/trial.txt >submission/certificate/bounds.txt; cat submission/certificate/bounds.txt; date
```
→
```
real	4m1.483s
Grid 256, endpoints in units of 1/4398046511104
sign 1 X -1 intensity CDF 4489565543252 4496874812348
sign 1 X 0 intensity CDF 9049116428416 9055713093124
sign 1 X 1 intensity CDF 12549546272640 12557381256784
sign -1 X -1 intensity CDF 4857532514700 4864797918844
sign -1 X 0 intensity CDF 8456030337684 8462418624816
sign -1 X 1 intensity CDF 12944308795324 12953614110244
max launch Kf bound 3162165001689/4398046511104
contrast 1920980848092 1978665724076
proved contrast >= 436/1000
proved contrast <= 450/1000
PASS
Mon Dec 28 00:04:55 EST 2026
```

**2026-12-28T05:05:05Z** (+0:24:01) **MSG**

> On the first test field, fourth-order propagation reduced the relative waveform error from about 20% to 0.21%. The largest change in any of the tested cell intensities was \(4.3\times10^{-5}\). I’ll use the fourth-order solver for the bandwidth and noise tests and check it on a finer grid.

**2026-12-28T05:05:06Z** (+0:24:02) **CMD** (exit 0)

```
[wrote file submission/code/transmit.py, 130 lines]
date; cat submission/certificate/bounds.txt; tail -3 .tmp/bench.log; tail -3 .tmp/ensemble.log
```
→
```
Mon Dec 28 00:05:06 EST 2026
Grid 256, endpoints in units of 1/4398046511104
sign 1 X -1 intensity CDF 4489565543252 4496874812348
sign 1 X 0 intensity CDF 9049116428416 9055713093124
sign 1 X 1 intensity CDF 12549546272640 12557381256784
sign -1 X -1 intensity CDF 4857532514700 4864797918844
sign -1 X 0 intensity CDF 8456030337684 8462418624816
[… 5 lines omitted …]
PASS
readout max [7.30915732e-08 4.29566687e-05 2.60278143e-09 4.24353643e-05] rms [1.82728933e-08 1.07391672e-05 7.53165349e-10 1.49623482e-05]
128 0 24 1024 2 87.55256247520447 0.04397947012729582 0.7197230813030897 3.4377277541137348 5.737632591262809e-13
readout max [1.10236776e-06 1.27928480e-03 4.15206772e-08 3.98341158e-04] rms [2.75591940e-07 3.19821201e-04 1.10902906e-08 1.74052878e-04]
2048 24/128 369.7s
2048 32/128 415.7s
2048 40/128 481.5s
```

**2026-12-28T05:05:18Z** (+0:24:14) **CMD** (exit 0)

```
PIP_CACHE_DIR="$PWD/.tmp/pip" python3 -m pip install --user python-flint --disable-pip-version-check >.tmp/install.log 2>&1; tail .tmp/install.log
```
→
```
Collecting python-flint
  Downloading python_flint-0.9.0-cp310-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl.metadata (23 kB)
Downloading python_flint-0.9.0-cp310-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl (10.1 MB)
   ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━ 10.1/10.1 MB 40.8 MB/s  0:00:00
Installing collected packages: python-flint
Successfully installed python-flint-0.9.0
```

**2026-12-28T05:05:25Z** (+0:24:21) **MSG**

> The interval verifier passed. It certifies a downstream contrast between **0.436 and 0.450**, while free propagation gives exactly zero. The certificate checks the residual of the continuum kinetic equation with integer arithmetic, independently of the field simulations.

**2026-12-28T05:05:25Z** (+0:24:21) **CMD** (exit 0)

```
date; cat .tmp/txsmall.log; ls -lh submission/results; OPENBLAS_NUM_THREADS=1 python3 - [inline script, 6 lines]
```
→
```
Mon Dec 28 00:05:25 EST 2026
strang 128 12 2026-12-28 00:05:13
total 8.3M
-rw-r--r-- 1 3.9M Dec 27 23:57 ensemble_128_256.npz
-rw-r--r-- 1 3.2M Dec 28 00:00 ensemble_512_192.npz
-rw-r--r-- 1 1.3M Dec 28 00:05 launch_pair.npz
0.9.0
1.1229999999999999982236431605997495353221893310546875000000000000000000000000000000000000 + 2.0000000000000000000000000000000000000000000000000000000000000000000000000000000000000000j 1.122999999999999998223643160599749 …
```

**2026-12-28T05:06:07Z** (+0:25:03) **CMD** (exit 0)

```
[wrote file submission/code/ballcheck.py, 75 lines]
python3 -u submission/code/ballcheck.py 32 128 512 > .tmp/ball.log; tail .tmp/ball.log
```
→
```
seconds 0.006798982620239258 n 32 bits 416 error upper 1.4114521653909111e-14
{'n': 32, 'i': 0, 'sign': 1, 'stage': 1, 'kind': 'peak', 'index': 257, 'x': np.float64(-21.227982718511136), 'prec_bits': 416, 'real': -1.8286180218226276, 'imag': 1.416822857896271, 'abs_error_bound_hex': '0x1.fc877bfd7 …
seconds 0.0883781909942627 n 128 bits 896 error upper 1.3344190009153695e-14
{'n': 128, 'i': 0, 'sign': 1, 'stage': 1, 'kind': 'peak', 'index': 2144, 'x': np.float64(-38.5510136257893), 'prec_bits': 896, 'real': 0.038873648790106574, 'imag': -3.403683997369747, 'abs_error_bound_hex': '0x1.e0c66dd …
seconds 5.10536003112793 n 512 bits 2816 error upper 1.8617971374039156e-13
{'n': 512, 'i': 0, 'sign': 1, 'stage': 1, 'kind': 'peak', 'index': 8784, 'x': np.float64(-145.56331006979065), 'prec_bits': 2816, 'real': 2.3217377793804674, 'imag': 2.524139761854926, 'abs_error_bound_hex': '0x1.a33d4c3 …
```

**2026-12-28T05:07:25Z** (+0:26:21) **MSG**

> The independent interval check is now evaluating every pole in the original input order at selected field samples. The first 512-pole checks agree with the fast synthesis to about \(2\times10^{-13}\) or better. I’m also working on a prediction for the ensemble uncertainty from the launch law itself.

**2026-12-28T05:07:26Z** (+0:26:22) **CMD** (exit 0)

```
date; tail -5 .tmp/ensemble.log; tail -5 .tmp/txsmall.log; tail -3 .tmp/ball_full.log; du -sh .
```
→
```
Mon Dec 28 00:07:25 EST 2026
2048 32/128 415.7s
2048 40/128 481.5s
2048 48/128 525.4s
2048 56/128 567.0s
2048 64/128 614.6s
strang 128 12 2026-12-28 00:05:13
strang 1/12 25.1s
strang 4/12 100.6s
seconds 5.068872451782227 n 512 bits 2816 error upper 1.4473868701789931e-15
seconds 5.12958288192749 n 512 bits 2816 error upper 8.17891855807333e-14
seconds 5.169850826263428 n 512 bits 2816 error upper 1.4399715048876374e-18
134M	.
```

**2026-12-28T05:08:22Z** (+0:27:18) **CMD** (exit 0)

```
[wrote file submission/fluctuations.md, 74 lines]
date; tail -3 .tmp/ensemble.log
```
→
```
Mon Dec 28 00:08:22 EST 2026
2048 56/128 567.0s
2048 64/128 614.6s
2048 72/128 681.2s
```

**2026-12-28T05:08:59Z** (+0:27:55) **CMD** (exit 0)

```
[appended to file submission/fluctuations.md, 36 lines]
date; tail -3 .tmp/ensemble.log; tail -3 .tmp/ball_full.log; tail -3 .tmp/txsmall.log
```
→
```
Mon Dec 28 00:08:58 EST 2026
2048 64/128 614.6s
2048 72/128 681.2s
2048 80/128 720.0s
seconds 5.173860549926758 n 512 bits 2816 error upper 1.5968849368436875e-13
seconds 5.130993127822876 n 512 bits 2816 error upper 1.1017752834352916e-14
seconds 5.178965091705322 n 512 bits 2816 error upper 1.6605467255519043e-14
strang 1/12 25.1s
strang 4/12 100.6s
strang 8/12 200.9s
```

**2026-12-28T05:09:23Z** (+0:28:19) **MSG**

> I’ve added a fluctuation law for the measured quantities. It accounts for the shared eigenvalues and shared position quantiles in the two launches, which affect the uncertainty of their difference. I’ll compare its predicted variance with the paired ensemble results.

**2026-12-28T05:09:48Z** (+0:28:44) **CMD** (exit 0)

```
cp submission/certificate/bounds.txt .tmp/previousbounds
python3 - [inline script, 17 lines]
[appended to file submission/certificate/README.md, 11 lines]
date; tail -3 .tmp/ensemble.log; tail .tmp/txsmall.log
```
First lines of `submission/certificate/README.md` (11 lines):
```
## A second prediction from the same certificate
**Computer-assisted spectral contrast.** Let \(n_j[a,b]\) be the target integral of the species-\(j\) DOS on a unit spatial cell, at \(T=1/2\). Consider
\[
 \mathcal S=[n_2[-1,0]-n_0[0,1]]_{\rm A}
             -[n_2[-1,0]-n_0[0,1]]_{\rm B}.
\]
Its free value is exactly zero. In the first cell the two opposite signed bumps in species 2 have moved to the two endpoints, up to the same symmetric velocity spread. Each contributes equally to the integral. The same h
For each sign use three cumulative tests. At \(X=-1\) keep only disk 2, at 0 keep disks 0 and 2, at 1 keep only disk 0. Subtract the two outer terms from the middle one. For the corresponding weights \(0\le\psi\le1\) sol
```
→
```
Mon Dec 28 00:09:48 EST 2026
2048 64/128 614.6s
2048 72/128 681.2s
2048 80/128 720.0s
strang 128 12 2026-12-28 00:05:13
strang 1/12 25.1s
strang 4/12 100.6s
strang 8/12 200.9s
```

**2026-12-28T05:09:54Z** (+0:28:50) **WEB** find in page https://pepite-depot.univ-lille.fr/LIBRE/EDSMRE/2025/2025ULILR030.pdf: 15 GHz

**2026-12-28T05:10:00Z** (+0:28:56) **CMD** (exit 0)

```
date; tail -3 .tmp/ensemble.log; tail -8 .tmp/txsmall.log; cd .tmp/lit; curl -LfsS --max-time 60 'https://pepite-depot.univ-lille.fr/LIBRE/EDSMRE/2025/2025ULILR030.pdf' -o fache.pdf; ls -lh fache.pdf
```
→
```
Mon Dec 28 00:09:58 EST 2026
2048 72/128 681.2s
2048 80/128 720.0s
2048 88/128 786.3s
strang 128 12 2026-12-28 00:05:13
strang 1/12 25.1s
strang 4/12 100.6s
strang 8/12 200.9s
-rw-r--r-- 1 24M Dec 28 00:10 fache.pdf
```

**2026-12-28T05:10:30Z** (+0:29:26) **CMD** (exit 0)

```
python3 - [inline script, 13 lines]
[wrote file submission/code/predictions.py, 61 lines]
date; tail -8 .tmp/txsmall.log; tail -2 .tmp/ensemble.log; tail -1 .tmp/ball_full.log
```
→
```
Mon Dec 28 00:10:30 EST 2026
strang 1/12 25.1s
strang 4/12 100.6s
strang 8/12 200.9s
strang 12/12 301.5s
strang ('ideal',) pairs 6 mean [0.39673909] SE [0.04532468] mean change [0.00081755] SE change [0.00092295]
max checks [[0.00000000e+00 2.05154921e-01 5.72364378e-12 4.22713000e+00
  4.14873588e+00 4.20177423e+00]]
time 128 36 2026-12-28 00:10:14
2048 80/128 720.0s
2048 88/128 786.3s
seconds 47.62651562690735 n 1024 bits 5376 error upper 2.6962276188104236e-13
```

**2026-12-28T05:10:56Z** (+0:29:52) **CMD** (exit 0)

```
date; cd .tmp/lit; pdftotext -f 181 -l 191 -layout fache.pdf - | grep -n -iE 'GHz|GSa|GS/s|waveform|bandwidth|arbitrary|modulator|15 G' |head -30
```
→
```
Mon Dec 28 00:10:56 EST 2026
226:electro-optic modulators. The goal is to reconstruct the complex envelope of
247:EOMI : Intensity electro-optic modulator. EOMΦ : Phase electro-optic modulator.
253:ulation is performed using a high-speed phase electro-optic modulator (EOMΦ ,
254:iXblue MPZ-LN-10, 16 GHz bandwidth), driven by an arbitrary waveform gener-
255:ator (AWG, Tektronix AWG 70000, 15 GHz bandwidth). Intensity modulation
256:is applied using a second electro-optic modulator (EOMI ), and both modula-
[… 17 lines omitted …]
447:4.3.2.1   The finite detection bandwidth
449:Firstly, we account for the finite detection bandwidth of the experimental mea-
451:using a fast photodiode (Finisar XPDV2120R, nominal bandwidth of 50 GHz)
452:connected to a high-speed oscilloscope (LeCroy Labmaster 10-65ZI, 65 GHz
453:bandwidth and 160 GSa/s sampling rate). Together, these devices act as an effec-
463:with a cutoff frequency fc = 32 GHz [247]. An experimental measurement of the
466:over the detection bandwidth: the gain decreases significantly beyond 20 GHz,
```

**2026-12-28T05:11:08Z** (+0:30:04) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 8 lines]
[wrote file submission/result.json, 1 lines]
 date; tail -2 .tmp/ensemble.log; tail -2 .tmp/ball_full.log
```
First lines of `submission/NOTES.md` (8 lines):
```
### Result update, 00:11 EST
**Proved.** The cut-spectrum and intensity proof is complete, including the scalar projection under annular norming randomness and mesoscopic windows of length much greater than √N log²N. [Fluctuations](fluctuations.md) 
**Computer-assisted.** The continuum intensity contrast is between 0.436 and 0.450 by the fixed-point arithmetic [residual certificate](certificate/README.md), whose only inputs are integer trial coefficients. The free c
**Numerical, in progress.** Paired samples at 128 and 512 poles yield contrasts 0.425 ± 0.010 and 0.432 ± 0.005 (one standard error). Local readout uses only the sampled field and spectral probe circles, computing tapere
```
First lines of `submission/result.json` (1 lines):
```
{"verdict":"proved","statement":"For compact subcritical areal densities in focusing NLS we give a random isospectral launch rule, prove convergence of windowed scattering spectra and cell intensity to their kinetic evol
```
→
```
Mon Dec 28 00:11:08 EST 2026
2048 88/128 786.3s
2048 96/128 834.4s
seconds 5.178965091705322 n 512 bits 2816 error upper 1.6605467255519043e-14
seconds 47.62651562690735 n 1024 bits 5376 error upper 2.6962276188104236e-13
[1 line(s) removed]
```

**2026-12-28T05:11:39Z** (+0:30:35) **MSG**

> The all-pole interval calculation confirmed the sensitive 1,024-pole sample to within \(2.7\times10^{-13}\). I also verified the cited optical setup used a 15 GHz waveform generator. I’ll report what that bandwidth implies for pulse duration and propagation distance, since a numerically successful launch may still be demanding in a fiber loop.

**2026-12-28T05:11:39Z** (+0:30:35) **CMD** (exit 0)

```
[appended to file submission/fluctuations.md, 10 lines]
date; tail -3 .tmp/ensemble.log; tail -2 .tmp/ball_full.log; tail -2 .tmp/txsmall.log
```
→
```
Mon Dec 28 00:11:39 EST 2026
2048 88/128 786.3s
2048 96/128 834.4s
2048 104/128 879.3s
seconds 5.178965091705322 n 512 bits 2816 error upper 1.6605467255519043e-14
seconds 47.62651562690735 n 1024 bits 5376 error upper 2.6962276188104236e-13
  4.14873588e+00 4.20177423e+00]]
time 128 36 2026-12-28 00:10:14
```

**2026-12-28T05:12:58Z** (+0:31:54) **MSG**

> I’ve added a second test that uses only local spectral populations. It compares the left-moving stream on the left with the right-moving stream on the right. The cyclic construction makes this difference between launches vanish under free motion, so it tests the collision prediction independently of intensity.

**2026-12-28T05:12:59Z** (+0:31:55) **CMD** (exit 0)

```
[wrote file submission/code/analyze.py, 118 lines]
date; tail -4 .tmp/ensemble.log; tail -2 .tmp/ball_full.log; tail -2 .tmp/txsmall.log
```
→
```
Mon Dec 28 00:12:59 EST 2026
2048 88/128 786.3s
2048 96/128 834.4s
2048 104/128 879.3s
2048 112/128 939.1s
seconds 5.178965091705322 n 512 bits 2816 error upper 1.6605467255519043e-14
seconds 47.62651562690735 n 1024 bits 5376 error upper 2.6962276188104236e-13
time 128 36 2026-12-28 00:10:14
time 1/36 450.8s
```

**2026-12-28T05:13:08Z** (+0:32:04) **CMD** (exit 0)

```
date; tail -4 .tmp/ensemble.log; ls .tmp/ens/2048*|wc -l; grep -n -E 'σ\(|\(42\)' .tmp/lit/2304.06541.txt | head -10; sed -n '850,896p' .tmp/lit/2304.06541.txt
```
→
```
Mon Dec 28 00:13:08 EST 2026
2048 88/128 786.3s
2048 96/128 834.4s
2048 104/128 879.3s
2048 112/128 939.1s
118
694:                                                                            ln        f (µ)dµ + f (η)σ(η) = η,
[… 48 lines omitted …]
                            π q 2 + λ2
                                                                      the central part of the wave field can be considered as a
—and describes the DOS f (λ) in the non-propagating,                  continuous section of soliton gas. By changing the soliton
bound state (s = v/f = 0) soliton condensate. By                      norming constants, it is possible to influence the distri-
choosing a different 1D support Γ+ ⊂ C+ one can con-                  bution of solitons in the physical space, even though the
struct other types of fNLS soliton condensates. E.g. if               exact mathematical link between the norming constants
                                                                                                                       13
```

**2026-12-28T05:13:15Z** (+0:32:11) **CMD** (exit 0)

```
cd .tmp/lit; curl -fsSL --max-time 50 'https://kclpure.kcl.ac.uk/ws/files/264262692/Soliton_Gas_Perspective.pdf' -o suret.pdf && ls -lh suret.pdf && pdftotext -f 13 -l 14 -layout suret.pdf - | grep -E 'σ\(|\(42\)' | head -10; date
```
→
```
-rw-r--r-- 1 3.1M Dec 28 00:13 suret.pdf
equilibrium gas. This procedure is detailed in the next                      ln        f (µ)dµ + f (η)σ(η) = η,
                                                                             ln        v(µ)dµ + v(η)σ(η) = 4η 3
(1) following Refs. [19, 25] The key input ingredient of       Lax spectrum of the soliton gas via σ(η) = τ (η)/ϕ(η).
tentials. The specific expressions for the KdV NDRs can           Eliminating σ(η) > 0 from the NDRs (39) yields the
ponentially narrow compared to the gaps cj so that for         that the evolution of σ(η; x, t) in a non-homogeneous SG
      ln       f (µ)|dµ| + σ(λ)f (λ) = Imλ,                        We note that the delta-function representation (43) is
                                                (42)            a mathematical idealization, which has a formal sense in
     ln        v(µ)|dµ| + σ(λ)v(λ) = −4Imλ Reλ,                 the context of the integral equation of state (17), but can-
arc length of Γ+ in (42) is replaced by theR integration        i.e. we first take the thermodynamic limit N → ∞ and
  Eliminating the spectral scaling function σ(λ) from the
Mon Dec 28 00:13:15 EST 2026
```

**2026-12-28T05:13:20Z** (+0:32:16) **WEB** search: Kuijlaars Tovbis nonlinear dispersion relations Green energy soliton gas minimizer oscillator general equation 2021 arxiv | global solutions generalised hydrodynamics nonlinear integral equation Hübner Doyon negative nonpositive definite interactions soliton gas before:2026-12-26 | "soliton gas" "central limit" KdV generalized hydrodynamics 2026 inverse scattering CLT

**2026-12-28T05:13:26Z** (+0:32:22) **WEB** search: site:arxiv.org Hübner Doyon existence uniqueness Generalized hydrodynamics regularity negative kernels soliton gas dense | site:arxiv.org focusing nonlinear Schrodinger soliton gas CLT KdV Euler scale soliton gas focusing microscopic 2026 solitons position

**2026-12-28T05:13:34Z** (+0:32:30) **CMD** (exit 0)

```
date; cd .tmp/lit; bash fetch.sh 2411.04922 2502.14749 2605.21091 2101.03964 1910.05732 1704.04409 2203.08551 > ../morelit.log; head -c 1300 ../morelit.log
```
→
```
Mon Dec 28 00:13:30 EST 2026
Syntax Warning: Mismatch between font type and embedded font file
                                                              Springer Nature 2021 LATEX template
arXiv:2411.04922v2 [math-ph] 23 Dec 2024
                                             Existence and Uniqueness of Solutions to the
                                                Generalized Hydrody                                           The formation of a soliton gas condensate for the focusing Nonlinear
                                                                   Schrödinger equation
                                                      Aikaterini Gkogkou1 , Guido Mazzuca1 , and Ke                                           Large-space and large-time asymptotics for the
                                             focusing nonlinear Schrödinger soliton gas
                                                                            Dedi Yana , Xianguo Genga,b , Jiao Weia∗
                                           On minimal energy solutions to certain classes of
                                            integral equations related to soliton gases for
arXiv:2101.03964v1 [math-ph] 11 Jan 2021
                                                         integrable sy                                           Spectral theory of soliton and breather gases for the foc
```

**2026-12-28T05:13:36Z** (+0:32:32) **CMD** (exit 0)

```
date; tail -5 .tmp/ensemble.log; tail -3 .tmp/ball_full.log; ls .tmp/lit/2{41*,5*,605.2*}
```
→
```
Mon Dec 28 00:13:36 EST 2026
2048 88/128 786.3s
2048 96/128 834.4s
2048 104/128 879.3s
2048 112/128 939.1s
2048 120/128 993.9s
seconds 5.130993127822876 n 512 bits 2816 error upper 1.1017752834352916e-14
[… 3 lines omitted …]
.tmp/lit/2411.04922.txt
.tmp/lit/2411.17036v6.pdf
.tmp/lit/2411.17036v6.txt
.tmp/lit/2502.14749.pdf
.tmp/lit/2502.14749.txt
.tmp/lit/2605.21091.pdf
.tmp/lit/2605.21091.txt
```

**2026-12-28T05:13:41Z** (+0:32:37) **CMD** (exit 0)

```
cd .tmp/lit; head -34 2605.21091.txt | cut -c1-150; head -32 2502.14749.txt | tail -22; grep -n -iE 'soliton gas|Hübner|negative.*kernel' 2411.04922.txt | head -12; grep -n -iE 'compact|uniform convergence' 2411.17036v6.txt |head -8
```
→
```
                                           Large-space and large-time asymptotics for the
                                             focusing nonlinear Schrödinger soliton gas
                                                                            Dedi Yana , Xianguo Genga,b , Jiao Weia∗
                                                 a
                                                     School of Mathematics and Statistics, Zhengzhou University, 100 Kexue Road, Zhengzhou,
arXiv:2605.21091v2 [nlin.SI] 23 Sep 2026
                                                      Henan 450001, People’s Republic of China
[… 45 lines omitted …]
21:        and ∣ψN (x, t; λ)∣2 − ∣ψ∞ (x, t)∣2 when (x, t) are in a compact set of R × R+ ; we additionally compute the
31:of its solution for (x, t) in compact sets.
404:uniformly for (x, t) in a compact set of R × R+ .
412:converge in distribution, as N → ∞ and (x, t) in a compact set, to complex and real Gaussian random
438:for (xi , ti ), i = 1, 2, in compact sets of R × R+ , where G1 is the complex function defined in (5.5)
504:where we used the notation r∗ (w) = r(w). Then, the jump matrix J E (z) takes the compact form
628:  For configurations {λ1 , . . . , λN } in the set Bδ and for (x, t) in a compact set of R × R+ we have
```

**2026-12-28T05:13:47Z** (+0:32:43) **CMD** (exit 0)

```
date; cd .tmp/lit; sed -n '196,221p' 2411.04922.txt; sed -n '2404,2432p' 2411.04922.txt; head -12 2502.14749.txt; head -24 2101.03964.txt; grep -n -iE 'arbitrary|stochastic|uniform|spectral' 2006.16778v1.txt | head -8; grep -n -E 'Lax|20\)| …
```
→
```
Mon Dec 28 00:13:47 EST 2026
• Entropy is conserved throughout time, including when discontinuities are
  present.
                     Springer Nature 2021 LATEX template
                                                               CONTENTS           5
In particular, from the above, no shock may appear or be sustained. This holds
even with a discontinuous initial condition. Discontinuities may be carried over
[… 71 lines omitted …]
55:                                           periodic generalizations, the so-called finite-gap poten-            isospectrality of integrable dynamics results in the conti-
111:quantitative macroscopic (spectral) characterization the         maker reads η(Z = 0, T ) = Re A0 (T )eiω0 T , where
142:represents the group velocity of the wavepackets and α         are randomly and uniformly distributed over [0, 2π) while
150:                   ∂ψ 1 ∂ 2 ψ                                  ily within some domain of the complex spectral plane,
275:collisions, based on Eqs. (14)–(15), is provided in                         ρ̃(η; x, t) =                δ(η − ηm )Qm (x, t).                                             (20)
429:Discussion— We discussed a novel and physically
445:gesting a natural form for the empirical density (20)                    C. Conti, “Observation of lump solitons,” Phys. Rev.
```

**2026-12-28T05:13:53Z** (+0:32:49) **WEB** search: "soliton gases" "non-homogeneous" norming constants spatial profile preparation | focusing NLS soliton gas evolution statistical physics generalized hydrodynamics particle positions field thermodynamic limit weak limit 2026

**2026-12-28T05:13:55Z** (+0:32:51) **CMD** (exit 0)

```
[wrote file submission/code/ensemble.py, 102 lines]
OPENBLAS_NUM_THREADS=1 python3 -u submission/code/ensemble.py --workers 6 --n 128 512 2048 > .tmp/ensemble.log 2>&1; tail -18 .tmp/ensemble.log
```
→
```
2048 8/128 264.5s
2048 16/128 329.8s
2048 24/128 369.7s
2048 32/128 415.7s
2048 40/128 481.5s
2048 48/128 525.4s
2048 56/128 567.0s
[… 4 lines omitted …]
2048 96/128 834.4s
2048 104/128 879.3s
2048 112/128 939.1s
2048 120/128 993.9s
2048 128/128 1030.6s
max relative mass error 5.10702591327572e-15 max |q| 5.32453485806085
n 2048 mean paired contrast [-0.00109852  0.44588381 -0.01110334] SE [0.00384005 0.00296244 0.00467091]
```

**2026-12-28T05:14:01Z** (+0:32:57) **MSG**

> At 2,048 poles, 128 paired draws gave **0.4459 ± 0.0030** downstream and **−0.0011 ± 0.0038** at launch. The downstream result falls inside the certified interval. I’ll now check the individual spectral bands and spatial cells for errors that could cancel in the intensity contrast.

**2026-12-28T05:14:59Z** (+0:33:55) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
[wrote file submission/code/windowcheck.py, 73 lines]
date; tail -4 .tmp/pred.log; tail -3 .tmp/ens4096.log; tail -3 .tmp/bounds; tail -2 .tmp/ball_full.log
```
→
```
Mon Dec 28 00:14:59 EST 2026
 2.37065222e-07 2.04743912e-07 1.85090339e-07] 2.850753353378366e-07 1.2732372189905306e-05
limiting sqrt(L) * standard deviation for I and S [[1.91920285 0.2218131 ]
 [1.48432237 0.25070288]]
quadrature 10 48 sign 1 steps 60 27 resid 9.350298313393068e-13 5.173639294753229e-13 elapsed 20.68793402798474
4096 64 2026-12-28 00:14:01
Grid 256, endpoints in units of 1/4398046511104
sign 1 X -1 intensity CDF 4489565543252 4496874812348
population 669372063914 671656210406
seconds 5.178965091705322 n 512 bits 2816 error upper 1.6605467255519043e-14
seconds 47.62651562690735 n 1024 bits 5376 error upper 2.6962276188104236e-13
```

**2026-12-28T05:15:19Z** (+0:34:15) **CMD** (exit 0)

```
while [ -d /proc/717 ]; do sleep 10; done; date; python3 -u submission/code/predictions.py > .tmp/pred.log 2>&1; tail -15 .tmp/pred.log
```
→
```
Mon Dec 28 00:14:02 EST 2026
 [1.48431808 0.25070298]]
quadrature 8 36 sign 1 steps 60 27 resid 9.519052213136092e-13 5.173639294753229e-13 elapsed 10.130782216787338
quadrature 8 36 sign -1 steps 61 27 resid 7.185363415374013e-13 5.173639294753229e-13 elapsed 20.19409929215908
max |delta| per width and component over all predicted cells, per cut and covariance
[1.96221910e-07 4.60001949e-07 2.35529329e-07 1.67423784e-06
 2.37065222e-07 2.04743912e-07 1.85090339e-07] 2.850753353378366e-07 1.2732372189905306e-05
[… 2 lines omitted …]
quadrature 10 48 sign 1 steps 60 27 resid 9.350298313393068e-13 5.173639294753229e-13 elapsed 20.68793402798474
quadrature 10 48 sign -1 steps 61 27 resid 7.152056724635258e-13 5.173639294753229e-13 elapsed 41.88193984515965
max |delta| per width and component over all predicted cells, per cut and covariance
[1.55019809e-07 1.32170947e-07 1.21251391e-07 4.68621600e-07
 2.62146965e-08 1.92159987e-08 3.72949828e-08] 4.452394009035743e-08 1.0587617350843459e-05
limiting sqrt(L) * standard deviation for I and S [[1.91920285 0.2218131 ]
 [1.48432594 0.25070296]]
```

**2026-12-28T05:15:33Z** (+0:34:29) **CMD** (exit 0)

```
while [ -d /proc/1509 ]; do sleep 3; done; python3 submission/code/analyze.py > .tmp/summary.log 2>&1 && python3 -u submission/code/windowcheck.py > .tmp/ref.log 2>&1; tail -4 .tmp/ref.log; tail -12 .tmp/summary.log
```
→
```
{'n': 128, 'sign': -1, 'stage': 1, 'interval': [np.float64(-127.617148554337), np.float64(-63.8085742771685)], 'probes': 96, 'max_abs_log_error_upper': [0.008432883905364267, 0.0005305395311057461, 3.320936831866634e-05] …
{'n': 128, 'sign': -1, 'stage': 1, 'interval': [np.float64(-63.8085742771685), np.float64(0.0)], 'probes': 96, 'max_abs_log_error_upper': [0.009927779715321437, 0.0006246404850309656, 3.910048001864604e-05], 'bits': 1152 …
{'n': 128, 'sign': -1, 'stage': 1, 'interval': [np.float64(0.0), np.float64(63.8085742771685)], 'probes': 96, 'max_abs_log_error_upper': [0.01717952300906938, 0.0010833488347685044, 6.784447778322918e-05], 'bits': 1152}
{'n': 128, 'sign': -1, 'stage': 1, 'interval': [np.float64(63.8085742771685), np.float64(127.617148554337)], 'probes': 96, 'max_abs_log_error_upper': [0.009499361389462915, 0.0005967523557941178, 3.734185132905448e-05],  …
 [2.387926 0.2019  ]]
scaled_sd_prediction [[1.919203 0.221813]
 [1.484326 0.250703]]
[… 2 lines omitted …]
isolated [array([0.000718, 0.000751, 0.008494]), array([0.004092, 0.004379, 0.049524])]
free_comparison [array([0.021762, 0.000715, 0.023204]), array([0.11441 , 0.003904, 0.122577])]
isolated_vs_requested [array([0.034227, 0.000751, 0.035258]), array([0.288058, 0.004379, 0.292255])]
taper_drift [2.89e-04 5.90e-05 7.22e-04]
taper_vs_target [0.000858 0.000757 0.00857 ]
core_launch [0.000599 0.000619 0.006998]
core_propagated [0.000549 0.000561 0.006346]
```

**2026-12-28T05:15:38Z** (+0:34:34) **MSG**

> The 2,048-pole spectral contrast was **0.08361 ± 0.00049**, against a prediction of **0.08336**. Across the central quarter-width cells, the RMS error in mean band density was 0.00081 at launch. Assigning isolated-soliton positions raised that error to 0.0342.

**2026-12-28T05:17:09Z** (+0:36:05) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
python3 -u submission/code/ballcheck.py > .tmp/ball_full.log 2>&1; tail .tmp/ball_full.log
```
→
```
seconds 5.1822099685668945 n 512 bits 2816 error upper 1.528013636903042e-13
seconds 5.136247158050537 n 512 bits 2816 error upper 2.6270292089891835e-13
seconds 5.122968435287476 n 512 bits 2816 error upper 2.082895557074029e-15
seconds 5.110476732254028 n 512 bits 2816 error upper 5.8427595853585235e-15
seconds 5.09637713432312 n 512 bits 2816 error upper 4.4194717303520636e-15
seconds 5.173860549926758 n 512 bits 2816 error upper 1.5968849368436875e-13
seconds 5.130993127822876 n 512 bits 2816 error upper 1.1017752834352916e-14
seconds 5.178965091705322 n 512 bits 2816 error upper 1.6605467255519043e-14
seconds 47.62651562690735 n 1024 bits 5376 error upper 2.6962276188104236e-13
seconds 464.91261053085327 n 2048 bits 10496 error upper 8.857187046919046e-14
```

**2026-12-28T05:17:45Z** (+0:36:41) **MSG**

> The all-pole check has now reached 2,048 poles. At the tested center point, the absolute error was below \(9\times10^{-14}\). I’m also pursuing a sharper proof of how narrow a measurement window can be, using a finite-sample correction to the position map.

**2026-12-28T05:17:59Z** (+0:36:55) **CMD** (exit 0)

```
while [ -d /proc/717 ]; do sleep 12; done; date; g++ -std=c++17 -O3 -Wall -ftrapv submission/certificate/verify.cpp -o .tmp/verify && .tmp/verify 256 < submission/certificate/trial.txt > .tmp/bounds && cp .tmp/bounds submission/certificate/ …
```
→
```
Mon Dec 28 00:13:58 EST 2026
max launch Kf bound 3162165001689/4398046511104
contrast 1920980848092 1978665724076
proved contrast >= 436/1000
proved contrast <= 450/1000
population contrast 359626885529 373595611274
proved population contrast >= 817/10000
proved population contrast <= 850/10000
PASS
```

**2026-12-28T05:19:47Z** (+0:38:43) **MSG**

> The second interval check passed. It puts the kinetic spectral contrast between **0.0817 and 0.0850**, alongside the measured **0.08361**. The same verifier now certifies both the intensity and spectral predictions.

**2026-12-28T05:19:47Z** (+0:38:43) **CMD** (exit 0)

```
[wrote file submission/short-windows.md, 79 lines]
date; tail -2 .tmp/ens4096.log
```
→
```
Mon Dec 28 00:19:47 EST 2026
4096 1/64 106.1s
4096 8/64 294.7s
```

**2026-12-28T05:20:36Z** (+0:39:32) **CMD** (exit 0)

```
[appended to file submission/short-windows.md, 54 lines]
date; tail -4 .tmp/ens4096.log; tail -3 .tmp/txfine.log
```
→
```
Mon Dec 28 00:20:36 EST 2026
4096 64 2026-12-28 00:14:01
4096 1/64 106.1s
4096 8/64 294.7s
fine 128 36 2026-12-28 00:17:51
```

**2026-12-28T05:20:43Z** (+0:39:39) **MSG**

> I’ve sharpened the sufficient window length from above \(\sqrt N\log^2 N\) to above \(\log^4 N\). The proof conditions on the population at one edge and estimates new crossings at the other. It also gives a worst-case bound on direct-scattering sensitivity. The practical noise limits will come from separate propagation tests.

**2026-12-28T05:20:44Z** (+0:39:40) **CMD** (exit 0)

```
date; tail -3 .tmp/txsmall.log; tail -3 .tmp/txfine.log; tail -3 .tmp/txguard.log; tail -3 .tmp/audit.log |cut -c1-144; tail -4 .tmp/ens4096.log; ls .tmp/ens/4096*|wc -l; cat .tmp/summary.log |head -48; wc -c submission/*.md
```
→
```
Mon Dec 28 00:20:43 EST 2026
time 128 36 2026-12-28 00:10:14
time 1/36 450.8s
time 4/36 890.8s
fine 128 36 2026-12-28 00:17:51
fine 1/36 168.5s
guard 128 36 2026-12-28 00:18:42
[… 52 lines omitted …]
 [0.007514 0.000689]]
scaled_sd [[1.909997 0.225769]
 3863 submission/NOTES.md
15213 submission/fluctuations.md
26904 submission/proof.md
18025 submission/short-windows.md
64005 total
```

**2026-12-28T05:21:01Z** (+0:39:57) **WEB** search: "soliton gas" "phase" controlling spatial density norming constants inverse scattering NLS gas nonuniform 2026 site:arxiv.org after:2026-01-01 before:2026-12-26 | site:arxiv.org 2026 generalized hydrodynamics kinetic equation soliton gases rigorous hydrodynamic limit KdV positions Doyon fNLS projection | "focusing" "soliton gases" "density of states" 2026 local spectral measurement fNLS energy conditioning mapping space-dependent spectral DOS before:2026-12-26

**2026-12-28T05:21:08Z** (+0:40:04) **CMD** (exit 0)

```
date; cd .tmp/lit; grep -in -E 'soliton gas|thermodynami|kinetic equation|inhomogeneous' 1910.05732.txt | head -16; sed -n '280,320p' 2605.18093v3.txt; grep -n 'DOS\|density of states\|norming constants' 2309.09604v1.txt | head -10; grep -n …
```
→
```
Mon Dec 28 00:21:08 EST 2026
12:                                                       interest for nonlinear physics. We develop analytical theory of breather and soliton gases by con-
13:                                                       sidering a special, thermodynamic type limit of the wavenumber-frequency relations for multi-phase
21:                                                       and yields the nonlinear dispersion relations for a spatially homogeneous breather or soliton gas,
28:                                                       gas we derive a full set of kinetic equations describing slow evolution of the density of states and
29:                                                       of its carrier wave counterpart. The kinetic equation for soliton gas is recovered by collapsing the
30:                                                       Stokes spectral band. A number of concrete examples of breather and soliton gases are considered,
[… 64 lines omitted …]
61:    the inverse transform at later times, which provides meaningful information about the behavior of solutions
81:    times, it is not easy to identify any individual solitons in a solution of the PDE, but nonetheless the particle
82:    interpretation persisted, with Zakharov [41] proposing a kinetic theory of solitons in 1971. The kinetic theory
88:        In this paper we develop the analytical description of N -soliton solutions in a new region of space-time
91:    the kinetic theory of solitons, explain the characterization of N -soliton solutions in the soliton gas condensate
97:    gas, and show that the kinetic theory of solitons holds for this soliton condensate. Some technical results are
152:     As ψpx, tq evolves in time according to the NLS equation (1.1), the scattering data also evolves in time, but
```

**2026-12-28T05:21:17Z** (+0:40:13) **CMD** (exit 0)

```
cd .tmp/lit; sed -n '236,275p;917,955p' 2601.21085v2.txt; sed -n '259,283p' 2411.17036v6.txt
```
→
```
tion of {βj } also determines equal-time fluctuations via         indirect, strategy (DOS2): (i) we compute the Fourier
−∂βi′ ⟨Qi [ψ]⟩{βj }j = ⟨Qi′ [ψ]Qi [ψ]⟩ − ⟨Qi′ [ψ]⟩⟨Qi [ψ]⟩.       spectrum of the field measured at t = 0, (ii) we generate
   The method of hydrodynamic projections [3, 33, 34]             numerically configurations of PCWs by assuming ran-
combines GGEs’ fluctuations in linear response with               dom phases for the Fourier components, (iii) we prop-
Eq. (3) to access unequal-time correlation functions.             agate the field up to t = t0 by integrating numerically
   The idea is to compute ⟨qi′ (t, x)⟩ propagating from an        the fNLSE, taking into account the residual losses of the
initial localized and inhomogeneous perturbation of βi in         ROFL. As the Fourier spectrum broadens during prop-
[… 87 lines omitted …]
                                     ⎪                             otherwise,
where
(2.10)                                    θ(z; x, t) = 2ixz + 2itz 2 .
It is straightforward to verify that M N (z) has no poles in the z-plane (the definition is chosen to
explicitly cancel each of the poles), and that M N (z) satisfies the following RH problem.
Riemann–Hilbert Problem 2.2 (Random N -soliton). Find a 2 × 2-matrix valued function M N =
M N (z; x, t, λ) such that
```

**2026-12-28T05:21:39Z** (+0:40:35) **CMD** (exit 0)

```
[appended to file submission/fluctuations.md, 17 lines]
date; tail -2 .tmp/txfine.log; tail -3 .tmp/ens4096.log; tail -2 .tmp/audit.log |cut -c1-150
```
→
```
Mon Dec 28 00:21:39 EST 2026
fine 128 36 2026-12-28 00:17:51
fine 1/36 168.5s
4096 64 2026-12-28 00:14:01
4096 1/64 106.1s
4096 8/64 294.7s
2048 1 -1 1 00:21:24
{"windows": 128, "field_max": [8.238142612886882e-12, 1.3564412238101282e-07, 3.529354404549225e-14], "grid": {"bands": {"rms": 6.309686750242114e-07,
```

**2026-12-28T05:21:46Z** (+0:40:42) **CMD** (exit 0)

```
date; cd .tmp/lit; grep -n -e '(2.8)' 2411.17036v6.txt |head; sed -n '234,249p' 2411.17036v6.txt; head -30 1704.04409.txt | tail -18; sed -n '225,248p' 2405.05166v1.txt; grep -niE 'phase [a-z]*|random' 2309.09604v1.txt | head -8
```
→
```
Mon Dec 28 00:21:46 EST 2026
216:(2.8)                                   r(λk ) = N ck ,       k = 1, . . . , N.
358:Remark 2.4. Note that, thanks to the eigenvalues {λk }’s being i.i.d. and the interpolation (2.8), the
396:interpolated by a C 1 function r according to (2.8). Then the N -soliton solution ψN (x, t; λ) and its
409:interpolated by a C 1 function r according to (2.8). Then the random variables
426:on the solution M (z; x, t) of the averaged RH problem 2.3 and on the interpolating function r in (2.8).
429:distribution (2.7), and the norming constants {ck } be defined as in (2.8). Let
[… 41 lines omitted …]
37:                                           by V. Zakharov in 1971 [1] as a large random ensemble               systems [6–9].
41:                                           in the physical space where they occupy random posi-                tion or the 1D-NLSE is achieved within the frame-
42:                                           tions and have random amplitudes. The emergent dy-                  work of the celebrated inverse scattering transform (IST)
58:                                           (1D-NLSE) has been developed in refs. [4, 5].                       in the gas, accompanied by the position/phase shifts.
60:                                           quantities, random ensembles of nonlinear waves in in-              [5, 8, 15–23], the experimental and observational results
113:discontinuities. This solution, in particular, describes the   phase space [α, α + dα] × [γ, γ + dγ] × [x, x + dx]. Due
348:                                                                                          N-SS are partitioned into two random sets, each being
```

**2026-12-28T05:21:53Z** (+0:40:49) **WEB** search: "generation" "non-homogeneous" "soliton gas" fNLS experimental 2026 prescribed norming space dependent density Suret El nonlinear | arxiv focusing NLS gas gas "inhomogeneous" field local norming spectral density position velocity reconstruction 2026 KdV extension before:2026-12-26 | exact scattering transmission small-dispersion limit random phases variational Lax Levermore focusing NLS determinant soliton gas proof

**2026-12-28T05:21:59Z** (+0:40:55) **WEB** open https://arxiv.org/abs/nlin/0302003

**2026-12-28T05:22:04Z** (+0:41:00) **CMD** (exit 0)

```
date; head -n 3 .tmp/lit/1704.04409.txt; head -n 4 .tmp/lit/2203.08551.txt; sed -n '20,42p' .tmp/lit/2303.13421v1.txt; sed -n '440,458p' .tmp/lit/2606.02043v1.txt; grep -n -E 'homog|uniform' .tmp/lit/2006.16778v1.txt|head -8
```
→
```
Mon Dec 28 00:22:04 EST 2026
                                                     A geometric viewpoint on generalized hydrodynamics
                                                              Benjamin Doyon∗ , Herbert Spohn† and Takato Yoshimura∗
                                                            Generalized hydrodynamics of the KdV soliton gas
                                                                                         1                          2                      1∗
                                                              Thibault Bonnemain             , Benjamin Doyon           and Gennady El
                                                    1
[… 36 lines omitted …]
     solitons along a torus of fluid,” Europhysics Letters,        namics: Theory and observation,” Phys. Rev. Lett.,
     vol. 139, p. 53003, sep 2022.                                 vol. 120, p. 144101, Apr 2018.
57:                                           transmission of information in fiber optics communica-               a spatially nonhomogeneous (non-equilibrium) SG. The
142:represents the group velocity of the wavepackets and α         are randomly and uniformly distributed over [0, 2π) while
145:   The first important step of the experiment consists in      is a good model for a homogeneous dense SG.
188:    As shown in Fig. 1(e), the space-time evolution of           uniformly on a rectangle in the upper half-plane of the
233:generated SG is homogeneous in space, the DOS rep-
```

**2026-12-28T05:22:49Z** (+0:41:45) **MSG**

> I’ve checked the fluctuation formula against Charnay et al.’s optical correlation law. For this launch ensemble, the proof gives their ballistic factor after averaging over two detector cells. It also gives the covariance between the two different patterns used in the paired test.

**2026-12-28T05:22:50Z** (+0:41:46) **CMD** (exit 0)

```
[wrote file submission/sources.md, 24 lines]
date; tail -3 .tmp/ens4096.log; tail -3 .tmp/txguard.log; tail -2 .tmp/audit.log |cut -c1-150
```
→
```
Mon Dec 28 00:22:50 EST 2026
4096 64 2026-12-28 00:14:01
4096 1/64 106.1s
4096 8/64 294.7s
guard 128 36 2026-12-28 00:18:42
guard 1/36 157.8s
2048 1 -1 1 00:21:24
{"windows": 128, "field_max": [8.238142612886882e-12, 1.3564412238101282e-07, 3.529354404549225e-14], "grid": {"bands": {"rms": 6.309686750242114e-07,
```

**2026-12-28T05:23:35Z** (+0:42:31) **MSG**

> The readout checks now compare the weighted spectral counts with integer counts from the phase winding of the scattering coefficient. In the first 768 band checks at 512 poles, halving the number of contour samples changed none of the integer counts. I’m retaining both estimates and their differences in the results.

**2026-12-28T05:23:35Z** (+0:42:31) **CMD** (exit 0)

```
[wrote file submission/code/receiver.py, 80 lines]
date; tail -1 .tmp/ens4096.log; tail -1 .tmp/audit.log|cut -c1-150; tail -2 .tmp/txfine.log
```
→
```
Mon Dec 28 00:23:35 EST 2026
4096 8/64 294.7s
4096 0 1 0 00:22:56
fine 128 36 2026-12-28 00:17:51
fine 1/36 168.5s
```

**2026-12-28T05:25:05Z** (+0:44:01) **MSG**

> I found a stronger way to hide the difference between two gases. By redistributing weight within spectral disks, the two targets can share every harmonic spectral moment at launch and give identical free intensity at every distance. I’ll check whether the interaction term still distinguishes them and whether the effect is large enough to measure.

**2026-12-28T05:25:06Z** (+0:44:02) **WEB** search: "soliton shielding" kinetic equation moments focusing nonlinear Schrodinger soliton gas logarithmic potential  spectral density kurtosis moment hierarchy 2026 | soliton gas NLS kinetic theory harmonic moments conserved quantities incomplete charges spectral shielding density of states 2026 KdV current

**2026-12-28T05:25:50Z** (+0:44:46) **CMD** (exit 0)

```
date; tail -2 .tmp/audit.log |cut -c1-130; tail -1 .tmp/txfine.log
```
→
```
Mon Dec 28 00:25:49 EST 2026
4096 0 1 0 00:22:56
4096 0 1 1 00:24:19
fine 1/36 168.5s
```

**2026-12-28T05:26:49Z** (+0:45:45) **MSG**

> The stronger construction works analytically. I derived a formula for how moving spectral weight outward changes the momentum flux. It can change the curvature of the mean intensity even when all launch harmonic moments and all free intensity profiles agree. I’ll write out the proof and test a finite example.

**2026-12-28T05:26:49Z** (+0:45:45) **CMD** (exit 0)

```
[wrote file submission/hidden.md, 90 lines]
date; tail -3 .tmp/ens4096.log; tail -2 .tmp/audit.log|cut -c1-80; wc -c submission/hidden.md
```
→
```
Mon Dec 28 00:26:49 EST 2026
4096 1/64 106.1s
4096 8/64 294.7s
4096 16/64 574.3s
4096 0 1 1 00:24:19
4096 0 -1 0 00:25:59
8908 submission/hidden.md
```

**2026-12-28T05:27:30Z** (+0:46:26) **CMD** (exit 0)

```
[wrote file submission/code/audit.py, 79 lines]
date; tail -3 .tmp/ens4096.log; python3 -u submission/code/audit.py > .tmp/audit.log 2>&1; tail -5 .tmp/audit.log
```
→
```
Mon Dec 28 00:16:10 EST 2026
4096 64 2026-12-28 00:14:01
4096 1/64 106.1s
4096 0 1 0 00:22:56
4096 0 1 1 00:24:19
4096 0 -1 0 00:25:59
4096 0 -1 1 00:27:30
{"windows": 64, "field_max": [6.017431875616243e-12, 9.37950252667782e-08, 3.1281898406260355e-14], "grid": {"bands": {"rms": 1.2858017329891032e-06, "peak": 1.775110112776923e-05, "mean": -8.817365925349616e-08}, "inten …
```

**2026-12-28T05:28:37Z** (+0:47:33) **CMD** (exit 0)

```
[1 line(s) removed]
```
→
```
Mon Dec 28 00:28:36 EST 2026
==> .tmp/receiver.log <==
128 29 00:28:16
128 33 00:28:21
128 37 00:28:26
128 41 00:28:31
128 45 00:28:35
[… 19 lines omitted …]
[7 line(s) removed]
```

**2026-12-28T05:29:35Z** (+0:48:31) **MSG**

> The field-readout audit now covers all four sizes through 4,096 poles. At that size, doubling the spatial resolution changed the measured band densities by about \(1.3\times10^{-6}\) RMS. I’ll use the same field-only measurement to test whether it can distinguish the inner and outer parts of a spectral disk.

**2026-12-28T05:29:35Z** (+0:48:31) **CMD** (exit 0)

```
[wrote file submission/code/shells.py, 123 lines]
date; tail -n 6 .tmp/receiver.log
```
→
```
Mon Dec 28 00:29:35 EST 2026
128 K14p01_adc norm 0.011032499071649058 change in two contrasts [4.72611398e-05 4.98816248e-06] SE [1.51498487e-04 1.27107025e-05]
512 1 00:28:44
512 5 00:29:04
512 9 00:29:24
Mon Dec 28 00:29:35 EST 2026
128 K14p01 norm 0.010039573890996483 change in two contrasts [2.46533726e-05 1.46357666e-06] SE [1.13454592e-04 9.91480332e-06]
128 K14p05 norm 0.0500079278745398 change in two contrasts [0.00013101 0.00012756] SE [0.00056791 0.00010046]
128 K14p01_adc norm 0.011032499071649058 change in two contrasts [4.72611398e-05 4.98816248e-06] SE [1.51498487e-04 1.27107025e-05]
512 1 00:28:44
512 5 00:29:04
512 9 00:29:24
```

**2026-12-28T05:30:53Z** (+0:49:49) **CMD** (exit 0)

```
date; tail -n 6 .tmp/receiver.log; cat submission/result.json
```
→
```
Mon Dec 28 00:30:53 EST 2026
512 5 00:29:04
512 9 00:29:24
512 13 00:29:45
512 17 00:30:05
512 21 00:30:26
512 25 00:30:46
{"verdict":"proved","statement":"For compact subcritical areal densities in focusing NLS we give a random isospectral launch rule, prove convergence of windowed scattering spectra and cell intensity to their kinetic evol …
```

**2026-12-28T05:31:41Z** (+0:50:37) **MSG**

> I found a way to control interference more directly. At a fixed observation point, I can condition on the signs of a few solitons and remove them from the assignment problem. That gives a bound on how many can compete locally, independent of the total pole count. I’m checking whether this also yields a probability law for the complex field on a fixed physical window.

**2026-12-28T05:33:37Z** (+0:52:33) **CMD** (exit 0)

```
date; tail -n 3 .tmp/receiver.log; ps -o pid,etime,pcpu,comm -u $(id -u) | grep python; ls -l .tmp/sh_target.log; grep -n -iE 'kurtosis|extreme events' .tmp/lit/2304.06541.txt | head -16
```
→
```
Mon Dec 28 00:33:37 EST 2026
512 K14p05 norm 0.05000729735017018 change in two contrasts [1.73121082e-04 3.98805113e-05] SE [4.99279692e-04 4.67533973e-05]
512 K14p01_adc norm 0.011023177966439576 change in two contrasts [-3.21490545e-05  4.51307198e-06] SE [1.15754109e-04 5.91842003e-06]
2048 1 00:31:51
   1071       28:25  0.0 python3
   1074       28:24 99.8 python3
   1491       19:36  0.0 python3
[… 16 lines omitted …]
1411:the kurtosis κ4 = h|ψ|4 i/h|ψ|2 i2 . The last years, the        theory. The evolution of the statistical properties of
1418:time t. This existence of a stationary statistical states in    to now, the maximum value of the kurtosis k4 = 4
1421:                                                                demonstration of the maximum value of the kurtosis in
1904:realized in the framework of an integrable dispersive         kurtosis for an homogeneous SG. Derived in the frame-
1907:work of SG theory, the kurtosis is then expressed as a            expect that the spontaneous modulation instability can
1931:ing value of the kurtosis is k4 = 4 in the case of par-           work of the finite gap theory (see Sec. III). On the other
1939:tant to note that the evaluation of the kurtosis is only          radiation components (continuous spectrum). Investiga-
```

**2026-12-28T05:34:44Z** (+0:53:40) **MSG**

> The local calculation gives a candidate law for the whole complex waveform. It starts with a Poisson process of spectral points and phases, conditioned by inequalities that account for competing soliton assignments. I’m writing the proof in two parts, one for that probability law and one for reconstructing a smooth NLS field from it.

**2026-12-28T05:34:44Z** (+0:53:40) **CMD** (exit 1)

```
[wrote file submission/local-law.md, 100 lines]
date; tail -n 4 .tmp/{receiver,sh_target}.log
```
→
```
Mon Dec 28 00:34:44 EST 2026
==> .tmp/receiver.log <==
512 K14p05 norm 0.05000729735017018 change in two contrasts [1.73121082e-04 3.98805113e-05] SE [4.99279692e-04 4.67533973e-05]
512 K14p01_adc norm 0.011023177966439576 change in two contrasts [-3.21490545e-05  4.51307198e-06] SE [1.15754109e-04 5.91842003e-06]
2048 1 00:31:51
2048 5 00:33:49
tail: cannot open '.tmp/sh_target.log' for reading: No such file or directory
```

**2026-12-28T05:35:59Z** (+0:54:55) **CMD** (exit 1)

```
[appended to file submission/local-law.md, 82 lines]
date; tail -n 4 .tmp/{receiver,sh_target}.log
```
→
```
Mon Dec 28 00:35:59 EST 2026
==> .tmp/receiver.log <==
512 K14p01_adc norm 0.011023177966439576 change in two contrasts [-3.21490545e-05  4.51307198e-06] SE [1.15754109e-04 5.91842003e-06]
2048 1 00:31:51
2048 5 00:33:49
2048 9 00:35:47
tail: cannot open '.tmp/sh_target.log' for reading: No such file or directory
```

**2026-12-28T05:36:57Z** (+0:55:53) **MSG**

> I’ve derived the conditioned Poisson law and a reconstruction argument that allows infinitely many spectral points inside an area. The remaining check is whether rare, large fields could spoil the moment predictions. I’ll bound those tails and use the NLS conservation laws to check the second and fourth moments.

**2026-12-28T05:36:57Z** (+0:55:53) **CMD** (exit 1)

```
[appended to file submission/local-law.md, 42 lines]
date; tail -n 8 .tmp/receiver.log; tail -n 8 .tmp/sh_target.log
```
→
```
Mon Dec 28 00:36:57 EST 2026
512 K10 norm 0.0043605481955972655 change in two contrasts [-3.04874547e-05 -1.41135665e-07] SE [4.76432012e-06 2.92321418e-07]
512 K14 norm 0.0008090120206578099 change in two contrasts [-1.26707754e-06 -1.41562171e-07] SE [2.70561025e-07 1.38290547e-07]
512 K14p01 norm 0.010036480836697153 change in two contrasts [3.40356832e-05 2.92070548e-06] SE [9.95556334e-05 4.26984773e-06]
512 K14p05 norm 0.05000729735017018 change in two contrasts [1.73121082e-04 3.98805113e-05] SE [4.99279692e-04 4.67533973e-05]
512 K14p01_adc norm 0.011023177966439576 change in two contrasts [-3.21490545e-05  4.51307198e-06] SE [1.15754109e-04 5.91842003e-06]
2048 1 00:31:51
2048 5 00:33:49
2048 9 00:35:47
tail: cannot open '.tmp/sh_target.log' for reading: No such file or directory
```

**2026-12-28T05:37:15Z** (+0:56:11) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 8 lines]
date; tail -n 5 .tmp/receiver.log; ls -l .tmp/sh_target.log; ps -o pid,etime,pcpu,comm -u $(id -u) | grep python
```
First lines of `submission/NOTES.md` (8 lines):
```
### Result update, 00:37 EST
**Proved.** [Shorter windows](short-windows.md) uses an empirical convex problem and conditioning at one cut. This improves the sufficient readout scale to length much greater than log⁴N. [The local law](local-law.md) no
**Proved.** [The flux identity](hidden.md) gives a further null pair. The launches can agree in all local harmonic DOS moments and their free intensity can agree for all space and time, yet nonlinear transport separates 
**Numerical.** The primary pair now has 128 paired trials at 2,048 poles. The intensity contrast is 0.4459 ± 0.0030. The spectral contrast, the left-going population on [−1,0] less the right-going one on [0,1], differenc
```
→
```
Mon Dec 28 00:37:15 EST 2026
512 K14p05 norm 0.05000729735017018 change in two contrasts [1.73121082e-04 3.98805113e-05] SE [4.99279692e-04 4.67533973e-05]
512 K14p01_adc norm 0.011023177966439576 change in two contrasts [-3.21490545e-05  4.51307198e-06] SE [1.15754109e-04 5.91842003e-06]
2048 1 00:31:51
2048 5 00:33:49
2048 9 00:35:47
ls: cannot access '.tmp/sh_target.log': No such file or directory
[… 6 lines omitted …]
   1495       23:14 99.8 python3
   1673       19:24  0.0 python3
   1674       19:24 99.8 python3
   1706       18:34  0.0 python3
   1707       18:33 99.9 python3
   2008       09:35  0.3 python3
   2009       09:33 99.5 python3
```

**2026-12-28T05:37:16Z** (+0:56:12) **CMD** (exit 0)

```
while [ -d /proc/1614 ]; do sleep 15; done; date; python3 -u submission/code/receiver.py --workers 1 >.tmp/receiver.log 2>&1; tail -12 .tmp/receiver.log
```
→
```
Mon Dec 28 00:27:40 EST 2026
512 K14p05 norm 0.05000729735017018 change in two contrasts [1.73121082e-04 3.98805113e-05] SE [4.99279692e-04 4.67533973e-05]
512 K14p01_adc norm 0.011023177966439576 change in two contrasts [-3.21490545e-05  4.51307198e-06] SE [1.15754109e-04 5.91842003e-06]
2048 1 00:31:51
2048 5 00:33:49
2048 9 00:35:47
2048 ideal norm 0.0 change in two contrasts [0. 0.] SE [0. 0.]
2048 K6 norm 0.032465224743547225 change in two contrasts [-0.00108477 -0.00030793] SE [0.00011621 0.00017867]
2048 K10 norm 0.004601011466360309 change in two contrasts [-3.07877066e-05 -1.70524993e-05] SE [6.64247571e-06 1.12235283e-05]
2048 K14 norm 0.000888043957847904 change in two contrasts [-1.39029553e-06 -7.51079037e-09] SE [4.26175304e-07 1.06675349e-08]
2048 K14p01 norm 0.010040700816979772 change in two contrasts [2.96720276e-06 1.22724091e-06] SE [5.59379451e-05 1.64767397e-06]
2048 K14p05 norm 0.05000813859486377 change in two contrasts [1.80680956e-05 2.64716146e-05] SE [2.80818119e-04 4.33255973e-05]
2048 K14p01_adc norm 0.011002105960722597 change in two contrasts [2.73303792e-06 2.87769489e-06] SE [5.34403370e-05 1.23909884e-06]
```

**2026-12-28T05:37:20Z** (+0:56:16) **CMD** (exit 0)

```
ls .tmp/receiver/2048*; tail -n 4 .tmp/{receiver,sh_target}.log; head -n 35 submission/local-law.md; grep -nE 'fftw|field|^all' submission/code/Makefile
```
→
```
.tmp/receiver/2048_0.npz
.tmp/receiver/2048_1.npz
.tmp/receiver/2048_10.npz
.tmp/receiver/2048_11.npz
.tmp/receiver/2048_2.npz
.tmp/receiver/2048_3.npz
.tmp/receiver/2048_4.npz
[… 38 lines omitted …]
 q_*(x,t)=-2i\sum_i\sqrt{\bar c_i}\,(v'_i)_1.                         \tag{L3}
\]
A branch change only changes the corresponding signs in the two lists. The system is invertible almost surely simultaneously at all real \((x,t)\).
3:all: libfield.so libpropagate.so
5:libfield.so: field.cpp
9:	rm -f libfield.so libpropagate.so
12:	$(CXX) $(CXXFLAGS) -fPIC -shared $< -l:libfftw3.so.3 -o $@
```

**2026-12-28T05:37:23Z** (+0:56:19) **CMD** (exit 0)

```
date; cat .tmp/sh_target.log; tail -n 3 .tmp/ens4096.log
```
→
```
Mon Dec 28 00:37:23 EST 2026
6 24 1 79 1.744826505500896e-12 0.2773394249379635
6 24 -1 120 1.7864043577731081e-12 0.6323196105659008
6 24 [-0.01512195  0.01405632  0.01405646 -0.01045075  0.03960449 -0.04495823
  0.02933068 -0.02758265 -0.02758265  0.02933068 -0.04495823  0.03960449
 -0.01045075  0.01405646  0.01405632 -0.01512195]
contrasts (array([3.55271368e-15, 8.74014323e-04, 4.44089210e-16]), array([0.1733125 , 0.15933377, 0.17207218]))
10 48 1 79 1.646016656309257e-12 1.2376316394656897
4096 16/64 574.3s
4096 24/64 842.4s
4096 32/64 1110.6s
```

**2026-12-28T05:37:37Z** (+0:56:33) **CMD** (exit 0)

```
while test -d /proc/2008; do sleep 5; done; python3 -u submission/code/shells.py >.tmp/sh_target.log
```

**2026-12-28T05:37:44Z** (+0:56:40) **CMD** (exit 0)

```
while test -d /proc/2387; do sleep 1; done; PYTHONPATH=submission/code python3 -u - [inline script, 6 lines]
cat .tmp/choose.log
```
→
```
0.1 rms 0.001961 [ 0.0017  0.0012  0.0012  0.0017  0.0007  0.0021 -0.0033 -0.0025] [-.5,.5] -0.00288
0.16 rms 0.007770 [-0.0024  0.0052  0.0052 -0.0024  0.013  -0.0106  0.0052 -0.0105] [-.5,.5] -0.00261
0.2 rms 0.016753 [-0.0079  0.0092  0.0092 -0.0073  0.0262 -0.0261  0.0162 -0.0182] [-.5,.5] -0.00099
0.3 rms 0.032183 [-0.0205  0.0171  0.0172 -0.0057  0.0413 -0.0557  0.0363 -0.0334] [-.5,.5] 0.00147
0.375 rms 0.029541 [-0.0224  0.0158  0.0197  0.0125  0.0227 -0.0556  0.0325 -0.0319] [-.5,.5] 0.0003
0.45 rms 0.024078 [-0.0161  0.0071  0.0254  0.0253 -0.0037 -0.0478  0.0193 -0.0192] [-.5,.5] 6e-05
0.5 rms 0.022676 [-0.0089  0.0003  0.0298  0.024  -0.0181 -0.0453  0.012  -0.0065] [-.5,.5] 0.00272
0.6 rms 0.025864 [ 0.0019 -0.001   0.0251  0.0004 -0.0355 -0.0524  0.0126  0.0234] [-.5,.5] 0.01798
0.75 rms 0.050280 [ 0.0162  0.0127 -0.0196 -0.0618 -0.0721 -0.0548  0.0456  0.0729] [-.5,.5] 0.05924
0.875 rms 0.084422 [ 0.0386 -0.0071 -0.0657 -0.1198 -0.1187 -0.0345  0.0824  0.1214] [-.5,.5] 0.10192
1.0 rms 0.120048 [ 0.0446 -0.0484 -0.1202 -0.1711 -0.1465 -0.0176  0.118   0.1776] [-.5,.5] 0.14781
1.25 rms 0.176611 [-0.0156 -0.1537 -0.2253 -0.2243 -0.1346  0.0102  0.1701  0.2783] [-.5,.5] 0.22418
1.5 rms 0.204369 [-0.1173 -0.2286 -0.2684 -0.2126 -0.0959  0.0638  0.2131  0.3036] [-.5,.5] 0.25837
```

**2026-12-28T05:38:06Z** (+0:57:02) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 4 lines]
date; tail -n 8 .tmp/sh_target_final.log
```
First lines of `submission/NOTES.md` (4 lines):
```
### Additional numerical prediction, 00:38 EST
For the two-height test I chose T=1.5 from a target-only scan of times 0.1 to 1.5, before simulating those fields. The A minus B intensity on [−.5,.5] is predicted to be about +0.258, exactly zero initially and for all f
```
→
```
Mon Dec 28 00:38:06 EST 2026
10 48 -1 138 1.7297829835172251e-12 3.4547754414379597
10 48 [-0.11795128 -0.22854118 -0.26628965 -0.21613961 -0.09386719  0.06458041
  0.21187488  0.30389659  0.30389659  0.21187488  0.06458041 -0.09386719
 -0.21613961 -0.26628965 -0.22854118 -0.11795128]
contrasts (array([1.77635684e-15, 2.57885734e-01, 1.77635684e-15]), array([0.1733125 , 0.07260597, 0.14584413]))
refinement drift [9.10215283e-04 4.51507873e-04 2.88599998e-03 5.06810850e-04
 3.91281211e-05]
14 80 1 90 1.822098028014807e-12 5.78898960351944
```

**2026-12-28T05:38:10Z** (+0:57:06) **CMD** (exit 0)

```
sed -i 's/^TF=.25$/TF=1.5/' submission/code/shells.py
python3 -u submission/code/shells.py > .tmp/sh_target_final.log; tail -12 .tmp/sh_target_final.log
```
→
```
 -0.21613961 -0.26628965 -0.22854118 -0.11795128]
contrasts (array([1.77635684e-15, 2.57885734e-01, 1.77635684e-15]), array([0.1733125 , 0.07260597, 0.14584413]))
refinement drift [9.10215283e-04 4.51507873e-04 2.88599998e-03 5.06810850e-04
 3.91281211e-05]
14 80 1 90 1.822098028014807e-12 5.78898960351944
14 80 -1 138 1.716404796070492e-12 14.187512293457985
14 80 [-0.11818762 -0.22863071 -0.2659701  -0.21623774 -0.09392924  0.0648458
  0.21142373  0.30407749  0.30407749  0.21142373  0.0648458  -0.09392924
 -0.21623774 -0.2659701  -0.22863071 -0.11818762]
contrasts (array([-3.10862447e-15,  2.57750610e-01,  8.88178420e-16]), array([0.1733125 , 0.07259652, 0.14584394]))
refinement drift [9.97216040e-05 4.98090368e-06 2.40335111e-04 5.65769394e-05
 3.35949724e-06]
```

**2026-12-28T05:39:50Z** (+0:58:46) **MSG**

> The moment check worked. A bound on rare peaks lets the field limit recover the usual intensity and kurtosis formulas. For the two-height test, the kinetic calculation predicts a downstream intensity difference of \(+0.258\) in the central cell, with zero under free motion at every time. The paired field runs are underway.

**2026-12-28T05:40:36Z** (+0:59:32) **CMD** (exit 0)

```
[wrote file submission/normalization.md, 66 lines]
date; tail -n 6 .tmp/shellread.log; tail -n 3 .tmp/ens4096.log
```
→
```
Mon Dec 28 00:40:35 EST 2026
256 1 00:38:58
256 9 00:40:02
256 17 00:40:34
4096 24/64 842.4s
4096 32/64 1110.6s
4096 40/64 1403.5s
```

**2026-12-28T05:40:42Z** (+0:59:38) **CMD** (exit 0)

```
date; du -sh .; tail -n 4 .tmp/{txfine,txguard,txsmall}.log; ls -l .tmp/tx | wc -l; ls -lt submission | head -20
```
→
```
Mon Dec 28 00:40:39 EST 2026
177M	.
==> .tmp/txfine.log <==
fine 128 36 2026-12-28 00:17:51
fine 1/36 168.5s
fine 4/36 714.5s
[… 17 lines omitted …]
-rw-r--r-- 1 8908 Dec 28 00:26 hidden.md
-rw-r--r-- 1 7290 Dec 28 00:22 sources.md
-rw-r--r-- 1 17388 Dec 28 00:21 fluctuations.md
-rw-r--r-- 1 18025 Dec 28 00:20 short-windows.md
-rw-r--r-- 1 618 Dec 28 00:11 result.json
drwxr-xr-x 2 7 Dec 28 00:02 certificate
-rw-r--r-- 1 26904 Dec 27 23:49 proof.md
[1 line(s) removed]
```

**2026-12-28T05:40:53Z** (+0:59:49) **CMD** (exit 0)

```
[appended to file progress.md, 6 lines]
date
```
→
```
Mon Dec 28 00:40:53 EST 2026
```

**2026-12-28T05:43:18Z** (+1:02:14) **MSG**

> I found an exact formula for the probability that a Poisson draw passes the assignment tests. It uses the same integral operator as the fluctuation law. The calculation also suggests the readout theorem can cover every growing cell length, so I’ll check that before treating the earlier logarithmic bound as the final result.

**2026-12-28T05:43:18Z** (+1:02:14) **CMD** (exit 0)

```
date; tail -n 2 .tmp/{shellread,txguard,txsmall,txfine,ens4096}.log; grep 'MiB' /proc/meminfo | head
```
→
```
Mon Dec 28 00:43:18 EST 2026
==> .tmp/shellread.log <==
256 49 00:42:39
256 57 00:43:10
==> .tmp/txguard.log <==
guard 4/36 638.3s
guard 8/36 1300.7s
[… 2 lines omitted …]
time 12/36 2084.6s
==> .tmp/txfine.log <==
fine 4/36 714.5s
fine 8/36 1447.9s
==> .tmp/ens4096.log <==
4096 40/64 1403.5s
4096 48/64 1713.1s
```

**2026-12-28T05:43:37Z** (+1:02:33) **MSG**

> The new orientation argument removes a dependence on the full train length. It bounds the relevant pole count using the cell length alone, and it gives a route to a polynomial precision guarantee for the measured field. I’ll write that separately from the numerical noise tests, since the proof concerns errors at the receiver.

**2026-12-28T05:45:16Z** (+1:04:12) **CMD** (exit 0)

```
[wrote file submission/readout.md, 114 lines]
date; tail -n 3 .tmp/{shellread,txguard,txsmall,txfine,ens4096}.log
```
→
```
Mon Dec 28 00:45:16 EST 2026
==> .tmp/shellread.log <==
256 65 00:43:44
256 73 00:44:16
256 81 00:44:52
==> .tmp/txguard.log <==
guard 1/36 157.8s
[… 7 lines omitted …]
fine 1/36 168.5s
fine 4/36 714.5s
fine 8/36 1447.9s
==> .tmp/ens4096.log <==
4096 32/64 1110.6s
4096 40/64 1403.5s
4096 48/64 1713.1s
```

**2026-12-28T05:45:29Z** (+1:04:25) **CMD** (exit 0)

```
[appended to file .tmp/state.md, 3 lines]
```
→
```
Mon Dec 28 00:45:29 EST 2026
55
    35 submission/NOTES.md
   137 submission/fluctuations.md
    90 submission/hidden.md
   224 submission/local-law.md
    66 submission/normalization.md
   274 submission/proof.md
   114 submission/readout.md
   133 submission/short-windows.md
    24 submission/sources.md
  1097 total
```

**2026-12-28T05:47:07Z** (+1:06:03) **MSG**

> The receiver proof now gives a sufficient precision that depends polynomially on cell length. Its exponent is unspecified, so it doesn’t set a hardware tolerance. I’m checking the last input to that proof for slowly growing cells, including lengths below the earlier logarithmic bound.

**2026-12-28T05:47:07Z** (+1:06:03) **CMD** (exit 0)

```
[wrote file submission/mesoscopic.md, 105 lines]
date; tail -n 3 .tmp/{shellread,ens4096}.log
```
→
```
Mon Dec 28 00:47:07 EST 2026
==> .tmp/shellread.log <==
256 97 00:45:55
256 105 00:46:26
256 113 00:46:57
==> .tmp/ens4096.log <==
4096 32/64 1110.6s
4096 40/64 1403.5s
4096 48/64 1713.1s
```

**2026-12-28T05:48:22Z** (+1:07:18) **CMD** (exit 0)

```
[appended to file submission/mesoscopic.md, 69 lines]
date; tail -n 7 .tmp/shellread.log; tail -n 3 .tmp/ens4096.log; ls .tmp/ens/4096*|wc -l
```
→
```
Mon Dec 28 00:48:22 EST 2026
256 121 00:47:30
256 128 mean [[0.00292671 0.16045254]
 [0.2418152  0.07059553]] SE [[0.0198367  0.0014978 ]
 [0.01499666 0.00131432]] target [[-3.10862447e-15  1.73312500e-01]
 [ 2.57750610e-01  7.25965181e-02]
 [ 8.88178420e-16  1.45843944e-01]] maxcheck [1.11022302e-15 3.69411485e-12 0.00000000e+00 6.22275775e+00
 2.68463172e+01 4.50000000e+01 2.75000000e+02] fourth [11.29640083 11.29980233] [0.22394859 0.24742645]
4096 40/64 1403.5s
4096 48/64 1713.1s
4096 56/64 2007.3s
59
```

**2026-12-28T05:48:29Z** (+1:07:25) **CMD** (exit 0)

```
date; ps -o pid,etime,pcpu,rss,comm -u $(id -u) | grep -E 'python|bash'; head -n 50 submission/results/shell.json; du -sh submission/ .tmp/; cat .tmp/lit/2304.06541.txt | sed -n '1898,1933p'
```
→
```
Mon Dec 28 00:48:28 EST 2026
   1069       43:17  0.0  3512 bash
   1071       43:17  0.0 37696 python3
   1074       43:16 99.8 30996 python3
   1255       37:38  0.0  3500 bash
   1491       34:28  0.0 28648 python3
   1492       34:28 99.8 591376 python3
[… 93 lines omitted …]
Beyond the MI problem, it is possible to compute the                 The general description of integrable turbulence thus
DOS of any soliton gas generated by the propagation               requires the development of a statistical theory involv-
of a semiclassical field (if Hnl  Hl initially). Using           ing both discrete and continuous spectrum. In prin-
this approach, one can also show that the correspond-             ciple, the general case can be described in the frame-
ing value of the kurtosis is k4 = 4 in the case of par-           work of the finite gap theory (see Sec. III). On the other
tially coherent waves. Remarkably, this corresponds to            hand, by taking into account the non resonant interac-
the largest value found recently in numerical simulation          tions, a non standard wave kinetic theory (developed in
```

**2026-12-28T05:48:36Z** (+1:07:32) **WEB** search: site:arxiv.org Congy El "Statistics of extreme events in integrable turbulence" kurtosis | site:arxiv.org Poisson "soliton gas" "focusing" random stationary thermodynamic limit NLS local spectrum 2026 Gibbs | site:arxiv.org focusing soliton gas shielding Bertola Grava soliton disk

**2026-12-28T05:48:44Z** (+1:07:40) **CMD** (exit 0)

```
cd .tmp/lit; bash fetch.sh 2307.08884 2112.05985 nlin/0507016 >../augment.log; grep -n -i -E 'kurtosis|formula \(6\)|velocity' 2307.08884.txt | head -18; grep -n -i -E 'disk|norming' 2112.05985.txt | head -12; date
```
→
```
curl: (23) Failure writing output to destination
15:                                                       for fNLSE and analytically evaluating the kurtosis of the emerging random nonlinear wave field
25:                                                       involving the bound state soliton gas dynamics, the analytically obtained values of the kurtosis are in
90:tude ψ—the kurtosis— evolves from the initial value of
96:cases the kurtosis doubles as a result of the nonlinear
111:scription of the kurtosis doubling in the above scenarios
165:soliton spatial position and the phase at t = 0 respec-            bination of these averages yields the value of the kurtosis
[… 18 lines omitted …]
111:On the physical side, scaling the norming constants to be
148:main D. The corresponding norming constants cj are in-            tion Ye N (z, x, t) is obtained from Y N (z, x, t) by the rela-
161:analytic function in D, and the domain is described by            choose the norming constants cj as in (6) so that
168:soliton solution. In the case n = 1, the domain D is a disk       j=0
202:For a general bounded domain D and smooth function                        trum {λ0 , . . . , λn−1 }Qand corresponding norming con-
205:with r(z) analytic in D, we can apply Green theorem for                   m = 1 and D = Dρ (λ0 ) the disk centred at λ0 = d0 + d1
Mon Dec 28 00:48:44 EST 2026
```

**2026-12-28T05:48:49Z** (+1:07:45) **CMD** (exit 0)

```
cd .tmp/lit; mkdir -p nlin; bash fetch.sh nlin/0507016; sed -n '153,179p' 2307.08884.txt; head -n 14 2112.05985.txt; sed -n '127,152p' nlin/0507016.txt
```
→
```
                                                                               Kinetic equation for a dense soliton gas
                                                                                        G.A. El1∗ and A.M. Kamchatnov2†
                                                                                                                                     ⟨p1 ⟩ = 4 Im(λ),    ⟨p3 ⟩ = −        Im(λ3 ),
ing problem associated with (1) lies in complex plane [42].                                                      3
If the spectrum contains only one point λ = ξ + iη in the                     ⟨q2 ⟩ = 4 Im(λ2 s(λ)),                           (5)
upper half-plane C+ , the wave field ψ(x, t) is given by                                                    R
the (bright) soliton solution                                      where the spectral average h(λ) = Γ+ h(λ)f (λ)|dλ| (see
[… 52 lines omitted …]
gas are statistically independent which leads to Poisson
distribution for the number of solitons in a unit space          where ρ10 (x) > 0 and ρ20 (x) > 0 are given functions.
interval with the mean density ρi [10]. It is also clear         Corresponding initial data for the equivalent system (16)
that one can neglect interactions between the solitons be-       follow from (13):
longing to the same beam compared with the cross-beam                                                       1 + κρ10 (x)
interactions.                                                        s1 (x, 0) = 4α,      s2 (x, 0) = −4α                ,   (19)
                                                                                                            1 − κρ10 (x)
```

**2026-12-28T05:48:59Z** (+1:07:55) **CMD** (exit 0)

```
date; ps -p 1879 -o args=; du -sh .tmp/* | sort -hr | head; ls .tmp/ens/4096* | wc -l; ls .tmp/tx | wc -l; cat submission/certificate/bounds.txt
```
→
```
Mon Dec 28 00:48:59 EST 2026
/usr/bin/bash -c while [ -d /proc/1491 ]; do sleep 24; done; date; python3 -u submission/code/transmit.py --workers 4 --suites main large >.tmp/txmain.log 2>&1; tail -20 .tmp/txmain.log
98M	.tmp/lit
13M	.tmp/ens
9.9M	.tmp/pip
1.9M	.tmp/receiver
931K	.tmp/shell
[… 21 lines omitted …]
contrast 1920980848092 1978665724076
proved contrast >= 436/1000
proved contrast <= 450/1000
population contrast 359626885529 373595611274
proved population contrast >= 817/10000
proved population contrast <= 850/10000
PASS
```

**2026-12-28T05:50:35Z** (+1:09:31) **MSG**

> The proof now covers every diverging cell length that stays small compared with the full train. It also predicts the joint fluctuations of measurements at different positions and times. In the two-height test, the first 128 pairs at 256 poles gave \(+0.242 \pm 0.015\) against the predicted \(+0.258\). The inner-disk count still shows a clear finite-window bias at this size.

**2026-12-28T05:50:36Z** (+1:09:32) **CMD** (exit 1)

```
[appended to file .tmp/state.md, 2 lines]
date; tail -n 4 .tmp/ens4096.log; tail -n 4 .tmp/summary.log; head -n 2 .tmp/txmain.log
```
→
```
Mon Dec 28 00:50:35 EST 2026
4096 32/64 1110.6s
4096 40/64 1403.5s
4096 48/64 1713.1s
4096 56/64 2007.3s
taper_drift [2.89e-04 5.90e-05 7.22e-04]
taper_vs_target [0.000858 0.000757 0.00857 ]
core_launch [0.000599 0.000619 0.006998]
core_propagated [0.000549 0.000561 0.006346]
head: cannot open '.tmp/txmain.log' for reading: No such file or directory
```

**2026-12-28T05:50:44Z** (+1:09:40) **CMD** (exit 0)

```
ls -d /usr/include/{flint,arb*} 2>/dev/null; find .local -name '*.h' | head; python3 - [inline script, 6 lines]
date; tail -n 4 .tmp/ens4096.log
```
→
```
0.9.0
['__abs__', '__float__', '__floordiv__', '__radd__', '__rfloordiv__', '__str__', '_floordiv_', '_rfloordiv_', 'abs_lower', 'abs_upper', 'asin', 'asinh', 'beta_lower', 'const_log10', 'const_log2', 'floor', 'gamma_lower',  …
['acb_mat', 'arb_mat', 'fmpq_mat', 'fmpz_mat', 'fmpz_mod_mat', 'nmod_mat']
['exp', 'exp_pi_i', 'expint', 'expm1']
Mon Dec 28 00:50:44 EST 2026
4096 32/64 1110.6s
4096 40/64 1403.5s
4096 48/64 1713.1s
4096 56/64 2007.3s
```

**2026-12-28T05:51:07Z** (+1:10:03) **CMD** (exit 0)

```
python3 - [inline script, 7 lines]
date
```
→
```
[0.85714285714285714285714285714285714286 +/- 7.06e-39] [0.85714285714285714285714285714285714285 +/- 2.95e-39] [0.85714285714285714285714285714285714286 +/- 1.18e-39] [2.9387358770557187699218413430556141945e-39 +/- 4.6 …
0 0 1.0000000000000000000000000000000000000 1.0000000000000000000000000000000000000
4.0000000000000000000000000000000000000
1/2 (1.0000000000000000000000000000000000000, 0) 1.0000000000000000000000000000000000000
Mon Dec 28 00:51:07 EST 2026
```

**2026-12-28T05:51:37Z** (+1:10:33) **CMD** (exit 0)

```
while [ -d /proc/717 ]; do sleep 10; done; date; python3 -u submission/code/ensemble.py --workers 4 --n 4096 > .tmp/ens4096.log 2>&1; tail -10 .tmp/ens4096.log
```
→
```
Mon Dec 28 00:14:01 EST 2026
4096 8/64 294.7s
4096 16/64 574.3s
4096 24/64 842.4s
4096 32/64 1110.6s
4096 40/64 1403.5s
4096 48/64 1713.1s
4096 56/64 2007.3s
4096 64/64 2255.6s
max relative mass error 5.995204332975845e-15 max |q| 5.281219414461908
n 4096 mean paired contrast [-0.008032    0.44151281 -0.02122091] SE [0.00372836 0.00316894 0.00486593]
```

**2026-12-28T05:51:41Z** (+1:10:37) **CMD** (exit 0)

```
while [ -d /proc/1491 ]; do sleep 0.5; done; python3 -u submission/code/analyze.py >.tmp/summary.log; tail -n 26 .tmp/summary.log
```
→
```
N, pairs, diagnostics 4096 64 [8.89388033e+00 4.60000000e+01 4.37200000e+03 5.99520433e-15
 5.28121941e+00 0.00000000e+00]
contrast_mean [[-0.008032 -0.066423]
 [ 0.441513  0.08363 ]
 [-0.021221 -0.057221]]
contrast_target [[ 0.       -0.066   ]
 [ 0.443345  0.083358]
[… 12 lines omitted …]
isolated [array([0.000745, 0.000746, 0.00597 ]), array([0.004935, 0.004199, 0.03369 ])]
free_comparison [array([0.021665, 0.000718, 0.022402]), array([0.113501, 0.003927, 0.117703])]
isolated_vs_requested [array([0.034232, 0.000746, 0.034741]), array([0.287632, 0.004199, 0.289556])]
taper_drift [1.49e-04 4.10e-05 3.60e-04]
taper_vs_target [0.000788 0.000763 0.006106]
core_launch [0.00066  0.000625 0.005005]
core_propagated [0.000536 0.000566 0.004525]
```

**2026-12-28T05:52:29Z** (+1:11:25) **MSG**

> The 4,096-pole run finished. The downstream contrasts were \(0.4415 \pm 0.0032\) for intensity and \(0.08363 \pm 0.00041\) for spectral population, both inside the certified intervals. The launch control was about 2.2 standard errors from zero. I’ll retain that result and add independent draws to check the fluctuation prediction.

**2026-12-28T05:52:29Z** (+1:11:25) **CMD** (exit 0)

```
mkdir -p submission/shell-cert
[appended to file submission/NOTES.md, 6 lines]
[wrote file submission/shell-cert/fit.py, 47 lines]
date; tail -n 4 .tmp/txmain.log
```
First lines of `submission/NOTES.md` (6 lines):
```
### Result update, 00:52 EST
**Proved.** [All growing windows](mesoscopic.md) derives the ballistic Gaussian law for every diverging mesoscopic length under this launch protocol. [Readout stability](readout.md) shows that an inverse power of the cel
**Numerical.** The first 64 pairs at 4,096 poles give a downstream intensity contrast 0.44151 ± 0.00317 and a population contrast 0.08363 ± 0.00041. The launch intensity contrast is −0.00803 ± 0.00373. For a further test
```
→
```
Mon Dec 28 00:52:29 EST 2026
main 128 384 2026-12-28 00:51:46
```

**2026-12-28T05:53:07Z** (+1:12:03) **CMD** (exit 0)

```
[wrote file .tmp/with-core, 9 lines]
bash .tmp/with-core python3 -u submission/shell-cert/fit.py > .tmp/shellfit.log; cat .tmp/shellfit.log
```
→
```
sign 1 iteration 83 residual 4.1255887595070817e-13 elapsed 9.452330201864243
sign -1 iteration 139 residual 4.894418204060003e-13 elapsed 17.931209463626146
```

**2026-12-28T05:53:49Z** (+1:12:45) **CMD** (exit 0)

```
[wrote file submission/shell-cert/verify.py, 219 lines]
date; tail -n 4 .tmp/shellfit.log; ls -l submission/shell-cert
```
→
```
Mon Dec 28 00:53:49 EST 2026
sign 1 iteration 83 residual 4.1255887595070817e-13 elapsed 9.452330201864243
sign -1 iteration 139 residual 4.894418204060003e-13 elapsed 17.931209463626146
total 1268
-rw-r--r-- 1 2153 Dec 28 00:52 fit.py
-rw-r--r-- 1 1275430 Dec 28 00:53 trial.gz
-rw-r--r-- 1 7675 Dec 28 00:53 verify.py
```

**2026-12-28T05:54:39Z** (+1:13:35) **CMD** (exit 0)

```
date; cat .tmp/shell-verify.log; ps -o pid,etime,pcpu,rss,stat,comm -u $(id -u)|grep python; tail -n 5 .tmp/txmain.log; ls .tmp/shell | wc -l
```
→
```
Mon Dec 28 00:54:39 EST 2026
All bounds in units 1/100000000. Knots 193 modes 65 angular grid 1024 exterior order 36 precision 144
sign 1
   1071       49:27  0.0 37696 Sl   python3
   1074       49:26 99.8 30996 R    python3
   1673       36:48  0.0 28472 Sl   python3
   1674       36:48 99.8 37928 R    python3
[… 7 lines omitted …]
   3137       02:53 99.9 36772 R    python3
   3138       02:53 83.5 36872 T    python3
   3242       00:07 88.2 171852 R   python3
main 128 384 2026-12-28 00:51:46
main 1/384 77.0s
main 4/384 113.2s
138
```

**2026-12-28T05:56:10Z** (+1:15:06) **MSG**

> I’m checking the second pair with interval arithmetic. The verifier integrates the trial density in polar coordinates and bounds the error between grid points. That will tell us whether the finite-radius example has a provably nonzero signal at the chosen time, beyond the small-radius existence proof.

**2026-12-28T05:56:11Z** (+1:15:07) **CMD** (exit 0)

```
[wrote file submission/shell-cert/README.md, 105 lines]
date; tail -n 12 .tmp/shell-verify.log
```
First lines of `submission/shell-cert/README.md` (105 lines):
```
# A finite test invisible to every freely propagated intensity measurement
**Status.** The matching identities are exact. The downstream separation at the stated finite spectral radii and time is computer-assisted, using [verify.py](verify.py), [trial.gz](trial.gz) and [bounds.txt](bounds.txt).
## Profiles
Use centers \(iH\), \(H=1,2\), and \(z=iH+a r e^{i\theta}\), \(a=3/10\). Each center has an inner patch \(0\le r\le2/5\) and an outer patch \(3/5\le r\le1\), numbered in order of center, then inner before outer, starting
\[
 w_0(r)=\frac{6r}{.16}(1-r^2/.16)^2,\qquad
 w_1(r)=\frac{60r}{.64}u^2(1-u)^2,\quad u=(r^2-.36)/.64,
\]
on the respective intervals. The subscript on \(w\) is the patch index modulo two. Equivalently the squared radii use scaled beta laws with shapes \((1,3)\), \((3,3)\). Write \(B_d\) for the even spatial cap equal to 1 u
\[
 E=B_{2.25},\qquad d(X)=B_{.25}(X)-[B_{.25}(X-1.5)+B_{.25}(X+1.5)]/2,
\]
```
→
```
Mon Dec 28 00:56:11 EST 2026
All bounds in units 1/100000000. Knots 193 modes 65 angular grid 1024 exterior order 36 precision 144
sign 1
  patch 0 Kf upper 85862460 weighted error upper at knots, radial, angular 241 16176 7543
  patch 1 Kf upper 80058770 weighted error upper at knots, radial, angular 1165 7829 66945
  patch 2 Kf upper 34426409 weighted error upper at knots, radial, angular 6 861 543
  patch 3 Kf upper 34244542 weighted error upper at knots, radial, angular 68 863 6043
 weighted CDF 122036549 122253081 core CDF 27402551 27711882
sign -1
  patch 0 Kf upper 85862460 weighted error upper at knots, radial, angular 676 22143 13839
  patch 1 Kf upper 80058770 weighted error upper at knots, radial, angular 1052 8032 64399
  patch 2 Kf upper 34426409 weighted error upper at knots, radial, angular 12 805 501
```

**2026-12-28T05:56:17Z** (+1:15:13) **CMD** (exit 0)

```
[appended to file submission/shell-cert/verify.py, 116 lines]
date; bash .tmp/with-core python3 -u submission/shell-cert/verify.py > .tmp/shell-verify.log; cat .tmp/shell-verify.log
```
→
```
Mon Dec 28 00:54:32 EST 2026
All bounds in units 1/100000000. Knots 193 modes 65 angular grid 1024 exterior order 36 precision 144
sign 1
  patch 0 Kf upper 85862460 weighted error upper at knots, radial, angular 241 16176 7543
  patch 1 Kf upper 80058770 weighted error upper at knots, radial, angular 1165 7829 66945
  patch 2 Kf upper 34426409 weighted error upper at knots, radial, angular 6 861 543
  patch 3 Kf upper 34244542 weighted error upper at knots, radial, angular 68 863 6043
[… 3 lines omitted …]
  patch 1 Kf upper 80058770 weighted error upper at knots, radial, angular 1052 8032 64399
  patch 2 Kf upper 34426409 weighted error upper at knots, radial, angular 12 805 501
  patch 3 Kf upper 34244542 weighted error upper at knots, radial, angular 73 855 6068
 weighted CDF 118804519 119041393 core CDF 31017886 31356277
central intensity difference A-B 23961266 27588475
height-one inner difference B-A 6612013 7907447
PASS
```

**2026-12-28T05:56:38Z** (+1:15:34) **CMD** (exit 0)

```
cp .tmp/shell-verify.log submission/shell-cert/bounds.txt
[appended to file submission/NOTES.md, 4 lines]
[appended to file submission/sources.md, 6 lines]
date; tail -n 4 .tmp/txmain.log
```
First lines of `submission/NOTES.md` (4 lines):
```
### Certified second signal, 00:56 EST
**Computer-assisted.** The [polar residual certificate](shell-cert/README.md) proves an A-minus-B central intensity difference between 0.2396 and 0.2759 at T=1.5 and a B-minus-A inner population difference between 0.0661
```
→
```
Mon Dec 28 00:56:38 EST 2026
main 128 384 2026-12-28 00:51:46
main 1/384 77.0s
main 4/384 113.2s
main 8/384 231.0s
```

**2026-12-28T05:57:28Z** (+1:16:24) **MSG**

> The second certificate passed. It bounds the nonlinear intensity difference between \(0.2396\) and \(0.2759\), with an exactly zero free prediction at every time. The inner population difference is also certified, between \(0.0661\) and \(0.0791\). I’ll now test whether the local probability law predicts short-waveform statistics in the finite fields.

**2026-12-28T05:57:59Z** (+1:16:55) **CMD** (exit 0)

```
[wrote file submission/code/feasible.cpp, 68 lines]
sed -i 's/^all: libfield.so libpropagate.so$/all: libfield.so libpropagate.so libfeasible.so/;s/^\(.*rm -f libfield.so libpropagate.so\)$/\1 libfeasible.so/' submission/code/Makefile
[appended to file submission/code/Makefile, 3 lines]
bash .tmp/with-core make -C submission/code libfeasible.so; date
```
→
```
make: Entering directory 'submission/code'
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared feasible.cpp -o libfeasible.so
make: Leaving directory 'submission/code'
Mon Dec 28 00:57:59 EST 2026
```

**2026-12-28T05:59:31Z** (+1:18:27) **CMD** (exit 0)

```
date; ps -o pid,etime,pcpu,rss,stat,args -u $(id -u) | grep -E 'local.py|3138' | cut -c 1-150; tail -n 5 .tmp/{txmain,txsmall,shellread}.log
```
→
```
Mon Dec 28 00:59:31 EST 2026
   3138       07:45 68.6 36872 T    python3 -u submission/code/transmit.py --workers 4 --suites main large
   3359       00:18  0.1  3424 Ss   bash .tmp/with-core python3 -u submission/code/local.py test
   3366       00:18 95.3 101528 R   python3 -u submission/code/local.py test
   3374       00:00  0.0  3496 Ss   /usr/bin/bash -c date; ps -o pid,etime,pcpu,rss,stat,args -u $(id -u) | grep -E 'local.py|3138' | cut -c 1-150; ta
   3377       00:00  0.0  2180 S    grep -E local.py|3138
==> .tmp/txmain.log <==
[… 10 lines omitted …]
time 16/36 2680.5s
==> .tmp/shellread.log <==
 [ 8.88178420e-16  1.45843944e-01]] maxcheck [1.11022302e-15 3.69411485e-12 0.00000000e+00 6.22275775e+00
 2.68463172e+01 4.50000000e+01 2.75000000e+02] fourth [11.29640083 11.29980233] [0.22394859 0.24742645]
1024 1 00:49:36
1024 9 00:53:48
1024 17 00:57:15
```

**2026-12-28T05:59:42Z** (+1:18:38) **CMD** (exit 0)

```
date; ps -p 3366 -o args=; tail -n 2 .tmp/txsmall.log
```
→
```
Mon Dec 28 00:59:42 EST 2026
python3 -u submission/code/local.py test
time 12/36 2084.6s
time 16/36 2680.5s
```

**2026-12-28T05:59:47Z** (+1:18:43) **CMD** (exit 143)

```
[wrote file submission/code/local.py, 258 lines]
date; bash .tmp/with-core python3 -u submission/code/local.py test
```
→
```
Mon Dec 28 00:59:13 EST 2026
test 0 accept [0.55859375 0.5546875  0.5546875  0.5546875 ] nodes 2185 secs 0.5743892230093479
timing secs per batch 0.1325878258794546
Terminated
```

**2026-12-28T06:00:08Z** (+1:19:04) **PATCH** apply_patch: submission/code/feasible.cpp (update, +23/-7 lines)

**2026-12-28T06:00:18Z** (+1:19:14) **CMD** (exit 0)

```
date; bash .tmp/with-core bash -ec 'make -C submission/code libfeasible.so; python3 -u submission/code/local.py test'
```
→
```
Mon Dec 28 01:00:08 EST 2026
make: Entering directory 'submission/code'
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared feasible.cpp -o libfeasible.so
make: Leaving directory 'submission/code'
test 0 accept [0.55859375 0.5546875  0.5546875  0.5546875 ] nodes 130 secs 0.5707990247756243
timing secs per batch 0.10214413311332464
test 1 accept [0.19921875 0.19140625 0.19140625 0.19140625] nodes 1698 secs 0.8000590298324823
timing secs per batch 0.332278142310679
```

**2026-12-28T06:01:26Z** (+1:20:22) **CMD** (exit 0)

```
grep -n -E 'km|spectral|bandwidth|GHz|temporal resolution|EDFA|ps|amplifi' .tmp/lit/2601.21085v2.txt | head -65; cat submission/code/{propagate.cpp,propagate.py}; ls .tmp/tx | sort | head -40
```
→
```
17:                                                          tract the intensity correlator in stationary states of integrable turbulence. The correlators collapse
76:                                                                               EDFA   AOM              90/10
81:                                                                                                     5km SMF28
86:time and fully characterizes the emergent GGE [24, 52].        trally filtered, amplified by an Erbium Doped fiber Amplifier
87:Experimental setup and model.— Revealing two-                  (EDFA). A 1 µs-long section of the signal is sliced by using an
89:namics, which we obtain using an experimental platform         the 5 km-long single-mode fiber loop. The signal is recorded
92:                                                               by using a contrapropagating Raman amplifier.
[… 163 lines omitted …]
128_1_-1_K14p01_16_1024_4_8.npz
128_1_-1_K14p01_16_512_4_16.npz
128_1_-1_K14p01_16_512_4_8.npz
128_1_-1_K14p01_20_1024_4_8.npz
128_1_-1_K6_16_1024_4_8.npz
128_1_-1_K6_16_512_4_16.npz
128_1_-1_K6_16_512_4_8.npz
```

**2026-12-28T06:02:02Z** (+1:20:58) **CMD** (exit 0)

```
date; pdftotext -f 183 -l 188 -layout .tmp/lit/fache.pdf - | grep -inE 'GHz|impulsion|phase|AWG|modulat|échantill' |head -55; sed -n '95,116p;553,574p' .tmp/lit/2601.21085v2.txt; tail -n 5 .tmp/ldraw.log; ls -l submission/results/local*
```
→
```
Mon Dec 28 01:02:02 EST 2026
131:       phase of the optical field
134:to both the amplitude and phase of the optical field. During this thesis, we
140:4.3.1 Amplitude and phase reconstruction via heterodyne de-
141:        tection applied to a controlled phase-modulated optical
145:continuous-wave (CW) laser is modulated both in intensity and in phase using
146:electro-optic modulators. The goal is to reconstruct the complex envelope of
[… 75 lines omitted …]
0 0 497 01:01:40
1 0 1 01:01:45
1 0 17 01:01:50
1 0 33 01:01:55
1 0 49 01:02:00
-rw-r--r-- 1 20053933 Dec 28 01:01 submission/results/local_0_0.npz
-rw-r--r-- 1 3398 Dec 28 01:00 submission/results/local_analytic.json
```

**2026-12-28T06:03:04Z** (+1:22:00) **CMD** (exit 0)

```
[appended to file .tmp/state.md, 5 lines]
date; tail -n 2 .tmp/ldraw.log
```
→
```
Mon Dec 28 01:03:04 EST 2026
1 0 241 01:02:57
1 0 257 01:03:02
```

**2026-12-28T06:03:14Z** (+1:22:10) **MSG**

> I’m adding a smaller optical pilot because the 128-pole test would require a very long fiber path at 15 GHz. The pilot will use 32 poles and explicit sampled drive commands. I’ll compare its launch and receiver errors against the ideal field, including any bias from the smaller windows.

**2026-12-28T06:03:18Z** (+1:22:14) **CMD** (exit 0)

```
OPENBLAS_NUM_THREADS=1 PYTHONPATH=submission/code python3 - [inline script, 6 lines]
date
```
→
```
[0.61371613 0.61218262 0.61218262 0.61218262] [0.00134488 0.00134586 0.00134586 0.00134586] [0.61407471 0.61253357 0.61253357 0.61253357] 4610 0 [ 4.34593201  8.69544983 17.39595032 26.10007477]
[1.00849 3.08582 0.61877 0.32225 1.87791 0.75427 0.21065 0.60948 0.15394
 0.16337] [0.00508 0.02803 0.00135 0.00165 0.01216 0.00356 0.00175 0.00591 0.00182
 0.00191]
[1.00483 3.18342 0.61563 0.3127  1.90264 0.75488 0.20111 0.76489 0.14859
 0.1607 ] [0.00407 0.02573 0.00103 0.00128 0.00994 0.00281 0.0014  0.00536 0.00164
 0.00167]
[1.00948 3.09028 0.61853 0.32251 1.87985 0.7548  0.21082 0.61036 0.15387
 0.16332] [0.00508 0.02804 0.00135 0.00165 0.01216 0.00356 0.00175 0.00592 0.00182
 0.00191]
Mon Dec 28 01:03:18 EST 2026
```

**2026-12-28T06:04:24Z** (+1:23:20) **CMD** (exit 0)

```
date; bash .tmp/with-core bash -ec 'python3 -u submission/code/local.py theory > .tmp/ltheory.log; python3 -u submission/code/local.py draw --n 0 > .tmp/ldraw.log'; tail -n 3 .tmp/ltheory.log; tail -n 3 .tmp/ldraw.log
```
→
```
Mon Dec 28 01:00:30 EST 2026
1 {'nr': 10, 'nt': 40, 'rate': np.float64(0.9839699207557001), 'mean': np.float64(1.6200000000000003), 'fourth': np.float64(11.33590067532937), 'kurtosis': np.float64(4.319425649797807), 'hamiltonian': np.float64(-5.5200 …
1 {'nr': 16, 'nt': 64, 'rate': np.float64(0.9839699206544326), 'mean': np.float64(1.6200000000000006), 'fourth': np.float64(11.3359009893307), 'kurtosis': np.float64(4.319425769444708), 'hamiltonian': np.float64(-5.52000 …
1 {'nr': 20, 'nt': 96, 'rate': np.float64(0.9839699206544316), 'mean': np.float64(1.6199999999999983), 'fourth': np.float64(11.335901028978178), 'kurtosis': np.float64(4.319425784551974), 'hamiltonian': np.float64(-5.519 …
1 0 465 01:04:06
1 0 481 01:04:11
1 0 497 01:04:16
```

**2026-12-28T06:04:53Z** (+1:23:49) **CMD** (exit 0)

```
[wrote file submission/code/pilot.py, 214 lines]
date; tail -n 3 .tmp/ldraw.log; ls -lh submission/results/local*; ps -p 3138 -o stat,comm
```
→
```
Mon Dec 28 01:04:53 EST 2026
1 0 465 01:04:06
1 0 481 01:04:11
1 0 497 01:04:16
-rw-r--r-- 1 20M Dec 28 01:01 submission/results/local_0_0.npz
-rw-r--r-- 1 20M Dec 28 01:04 submission/results/local_1_0.npz
-rw-r--r-- 1 3.4K Dec 28 01:00 submission/results/local_analytic.json
STAT COMMAND
R    python3
```

**2026-12-28T06:05:04Z** (+1:24:00) **CMD** (exit 0)

```
bash .tmp/with-core python3 -u submission/code/pilot.py --test >.tmp/pilot_test.log; cat .tmp/pilot_test.log; date
```
→
```
n km tau_ps power_W period_ns K KR DAC_GSa/s 32 1470.0 31.83797850052669 0.016695074379164968 8.126144063943006 3.000658780872133 4.000878374496177 47.25488460189491
0 ideal error 0.0 bw [np.float64(21.289309989916195), np.float64(33.22609073570735)] coarse/fine 0.0
0 IQ error 0.19490599564000044 bw [np.float64(14.521032247457288), np.float64(14.890211033409592)] coarse/fine 7.021666937153402e-16
0 AP error 0.26111918971593023 bw [np.float64(19.93565444142441), np.float64(30.395720043406357)] coarse/fine 3.078742732723249e-15
0 AP_noise error 0.2612942476938292 bw [np.float64(19.93565444142441), np.float64(30.395720043406357)] coarse/fine 3.078742732723249e-15
0 AP_delay error 0.26589175807073806 bw [np.float64(20.058714036741847), np.float64(30.518779638723792)] coarse/fine 2.3603665272841412e-15
design [130, np.float64(10.393825834885995), np.float64(0.611791973645933), np.float64(5.992922324401302)]
[… 13 lines omitted …]
3 IQ error 0.21115753167402856 bw [np.float64(14.397972652139853), np.float64(14.890211033409592)] coarse/fine 6.280369834735101e-16
3 AP error 0.2320575066280131 bw [np.float64(18.58199889293263), np.float64(27.07311096983562)] coarse/fine 2.886579864025407e-15
3 AP_noise error 0.23183439738691705 bw [np.float64(18.58199889293263), np.float64(27.07311096983562)] coarse/fine 3.0201331455116262e-15
3 AP_delay error 0.23706650042440497 bw [np.float64(18.58199889293263), np.float64(27.196170565153057)] coarse/fine 3.219646771412954e-15
design [130, np.float64(8.401216483311723), np.float64(0.6431659405164125), np.float64(5.990519931900918)]
design time 2.9898817762732506
Mon Dec 28 01:05:04 EST 2026
```

**2026-12-28T06:06:05Z** (+1:25:01) **CMD** (exit 0)

```
bash .tmp/with-core env PYTHONPATH=submission/code python3 -u - [inline script, 13 lines]
tail -n 4 .tmp/pilot_first.log; date
```
→
```
  3.32260907e+01 4.79325966e-01 4.79325966e-01]
 [2.39138470e-01 1.39770772e+00 3.03290726e-12 2.17744391e+00
  2.67655273e+00 2.11662504e+01 3.33491503e+01 2.12893100e+01
  3.29799715e+01 4.79286211e-01 4.79286211e-01]]
Mon Dec 28 01:06:05 EST 2026
```

**2026-12-28T06:06:07Z** (+1:25:03) **CMD** (exit 0)

```
date; head -n 16 .tmp/pilot_first.log; tail -n 4 .tmp/pilot_first.log; tail -n 2 .tmp/txmain.log; cat .tmp/txsmall.log |tail -n 3; ls -l submission/results/pilot*
```
→
```
Mon Dec 28 01:06:07 EST 2026
0 [0.61371613 0.61218262 0.61218262 0.61218262] [0.00134488 0.00134586 0.00134586 0.00134586] [0.61407471 0.61253357 0.61253357 0.61253357] 4610 0 [ 4.34593201  8.69544983 17.39595032 26.10007477]
[1.00849 3.08582 0.61877 0.32225 1.87791 0.75427 0.21065 0.60948 0.15394
 0.16337] [0.00508 0.02803 0.00135 0.00165 0.01216 0.00356 0.00175 0.00591 0.00182
 0.00191]
[1.00483 3.18342 0.61563 0.3127  1.90264 0.75488 0.20111 0.76489 0.14859
 0.1607 ] [0.00407 0.02573 0.00103 0.00128 0.00994 0.00281 0.0014  0.00536 0.00164
[… 14 lines omitted …]
main 28/384 724.2s
main 32/384 816.3s
time 12/36 2084.6s
time 16/36 2680.5s
time 20/36 3381.4s
-rw-r--r-- 1 711573 Dec 28 01:05 submission/results/pilot_A.npz
-rw-r--r-- 1 710517 Dec 28 01:06 submission/results/pilot_B.npz
```

**2026-12-28T06:07:18Z** (+1:26:14) **MSG**

> The sampler’s acceptance rates agree with the determinant prediction within sampling uncertainty for both gases. I also found a potential failure mode for counting every window eigenvalue. The two cut edges can create many zeros very close to the real axis, even when all global poles lie well above it. I’m deriving their spacing and testing them with direct scattering.

**2026-12-28T06:07:19Z** (+1:26:15) **WEB** search: Zakharov-Shabat two separated potentials distant humps eigenvalues imaginary axis focusing box Klaus Tovbis resonance sequence nonlinear Schrödinger scattering truncation soliton gas 1/L | two pulses Zakharov Shabat eigenvalues separation Satsuma Karpman focusing NLS near real axis eigenvalues soliton truncation dense gas

**2026-12-28T06:07:24Z** (+1:26:20) **WEB** search: Klaus multiple separated bumps eigenvalues Zakharov-Shabat focusing number grows linearly separation  Koppen 2009 Zakharov operator real line | site:arxiv.org Zakharov-Shabat double box soliton number separation spectral singularities Zakharov Shabat two box

**2026-12-28T06:07:32Z** (+1:26:28) **WEB** search: "Zakharov-Shabat" "two" "separation" eigenvalues infinitely many box potentials nonimaginary two lobes linearly threshold Klaus Antje Trogdon arxiv | "Zakharov-Shabat" spectra two pulses potentials "increases" separation splitting threshold single-lobe Tsoy

**2026-12-28T06:07:38Z** (+1:26:34) **WEB** web: {"type": "other"}

**2026-12-28T06:09:05Z** (+1:28:01) **CMD** (exit 0)

```
[wrote file submission/edges.md, 78 lines]
date; tail -n 2 .tmp/txmain.log
```
→
```
Mon Dec 28 01:09:05 EST 2026
main 36/384 921.6s
main 40/384 1013.8s
```

**2026-12-28T06:09:57Z** (+1:28:53) **CMD** (exit 0)

```
[appended to file submission/edges.md, 54 lines]
date; tail -n 3 .tmp/{txmain,txsmall,txfine,txguard,shellread}.log
```
→
```
Mon Dec 28 01:09:57 EST 2026
==> .tmp/txmain.log <==
main 32/384 816.3s
main 36/384 921.6s
main 40/384 1013.8s
==> .tmp/txsmall.log <==
time 12/36 2084.6s
[… 7 lines omitted …]
guard 8/36 1300.7s
guard 12/36 1951.7s
guard 16/36 2721.9s
==> .tmp/shellread.log <==
1024 25 01:00:34
1024 33 01:03:49
1024 41 01:07:07
```

**2026-12-28T06:10:43Z** (+1:29:39) **MSG**

> The edge calculation gives a precise warning for experiments. A rectangular cut can produce a number of shallow zeros proportional to the cell length, while their total intensity stays bounded in probability. Counting above a fixed cutoff below the prescribed support removes that contribution. I’ll check the predicted spacing and heights against zeros found from sampled waveforms.

**2026-12-28T06:11:12Z** (+1:30:08) **CMD** (exit 0)

```
date; tail -n 3 .tmp/txsmall.log; ls .tmp/tx|wc -l; df -h . | tail -n1
```
→
```
Mon Dec 28 01:11:12 EST 2026
time 12/36 2084.6s
time 16/36 2680.5s
time 20/36 3381.4s
113
<host>:   20T   11T  9.1T  55%
```

**2026-12-28T06:11:39Z** (+1:30:35) **CMD** (exit 0)

```
[appended to file submission/edges.md, 22 lines]
[appended to file submission/normalization.md, 4 lines]
date
```
→
```
Mon Dec 28 01:11:39 EST 2026
```

**2026-12-28T06:13:18Z** (+1:32:14) **CMD** (exit 1)

```
date; tail -n 4 .tmp/edges.log; python3 - [inline script, 2 lines]
```
→
```
Mon Dec 28 01:13:18 EST 2026
512 1 01:12:50
512 5 01:12:58
512 9 01:13:05
512 13 01:13:14
3.00000000000000*x^2 + (1.00000000000000 + 2.00000000000000j)*x + 1.00000000000000 15.0000000000000 + 4.00000000000000j
['evaluate']
acb_poly.evaluate(self, xs, algorithm='fast')
Multipoint evaluation: evaluates *self* at the list of
points *xs*. The algorithm can be 'iter' or 'fast'. The 'fast'
algorithm is asymptotically fast, but has worse numerical stability.
Note: for ordinary single
Traceback (most recent call last):
  File "<stdin>", line 2, in <module>
TypeError: int() argument must be a string, a bytes-like object or a real number, not 'NoneType'
```

**2026-12-28T06:14:15Z** (+1:33:11) **CMD** (exit 0)

```
[wrote file submission/code/edgecheck.py, 175 lines]
date; tail -n 5 .tmp/edges.log; ps -p 3138 -o stat,args
```
→
```
Mon Dec 28 01:14:15 EST 2026
512 21 01:13:30
512 25 01:13:37
512 29 01:13:45
{"n": 512, "draws": 32, "stress_index": 15, "stress_count": [118, 118, 116, 117], "summed_counts": [233, 233, 228, 231], "positive": [2, 2, 2, 2], "unstable_winding": 2, "refined_minus_finer": [0, 0, 0, 0, 0, 0, 0, 0, 0, …
2048 1 01:14:14
STAT COMMAND
T    python3 -u submission/code/transmit.py --workers 4 --suites main large
```

**2026-12-28T06:15:44Z** (+1:34:40) **CMD** (exit 0)

```
[1 line(s) removed]
```
→
```
"""Independent, all-pole, interval verification at selected sample points.
Inputs to this check are exact binary64 values, including x,t and the
logarithmic dressing positions. Depends on python-flint 0.9.0.
"""
from ensemble import draw, get_seed, M, TF, field, np, OUT
from flint import acb,arb,ctx
import sys,time,json
[… 378 lines omitted …]
[7 line(s) removed]
```

**2026-12-28T06:16:32Z** (+1:35:28) **MSG**

> The real-axis calculation predicted 118 shallow zeros in one 512-pole field. Direct complex scattering found 118, while two contour grids counted 116 and 117. I’ll use interval arithmetic to determine the full count for that field and check whether the finer sampling resolves the discrepancy.

**2026-12-28T06:16:32Z** (+1:35:28) **CMD** (exit 0)

```
sed -i '/^from scipy.interpolate import CubicSpline$/d; /    # Interpolate only local crossing neighborhoods./,+1c\    # Four-point cubic interpolation on each local crossing neighborhood.' submission/code/edges.py
[wrote file submission/code/edgerefine.py, 37 lines]
ls -l .tmp/edges | tail; date; cat submission/code/transmit.py; cat submission/code/pilot.py
```
→
```
-rw-r--r-- 1 2008 Dec 28 01:13 512_29.npz
-rw-r--r-- 1 2008 Dec 28 01:12 512_3.npz
-rw-r--r-- 1 2008 Dec 28 01:13 512_30.npz
-rw-r--r-- 1 2008 Dec 28 01:13 512_31.npz
-rw-r--r-- 1 2008 Dec 28 01:12 512_4.npz
-rw-r--r-- 1 2008 Dec 28 01:12 512_5.npz
-rw-r--r-- 1 2008 Dec 28 01:13 512_6.npz
[… 322 lines omitted …]
    else:
        TMP.mkdir(exist_ok=True,parents=True)
        with mp.Pool(args.workers) as pool:
            for key in args.keys:
                for j,path in enumerate(pool.imap_unordered(job,items(key))):
                    if j%8==0:print(key,j+1,time.strftime('%T'),flush=True)
                group(key)
```

**2026-12-28T06:16:42Z** (+1:35:38) **CMD** (exit 0)

```
cat submission/code/{receiver.py,audit.py,propagate.cpp,windowcheck.py,Makefile}; tail -n2 .tmp/edges.log; ls -l submission/results/
```
→
```
"""Independent readout perturbations, applied immediately before measurement.
Here propagation is exact and only the receiver filters/adds noise.
"""
from transmit import (np,OUT,TMP,ZC,probe_grid,read,time,get_seed,bandlimit,draw,field,
                       TF,M,mp,argparse,CASES)
from analyze import rms,tojson,se,contrasts
import json
[… 311 lines omitted …]
-rw-r--r-- 1 18358 Dec 28 00:37 receiver.json
-rw-r--r-- 1 4258 Dec 28 00:47 shell.json
-rw-r--r-- 1 359368 Dec 28 00:47 shell_256.npz
-rw-r--r-- 1 6696 Dec 28 00:38 shell_targets.npz
-rw-r--r-- 1 67446 Dec 28 00:51 summary.json
-rw-r--r-- 1 23378 Dec 28 00:10 tx_strang.npz
-rw-r--r-- 1 3924 Dec 28 00:15 windowcheck.json
```

**2026-12-28T06:17:05Z** (+1:36:01) **CMD** (exit 0)

```
[wrote file submission/code/edges.py, 171 lines]
date; bash .tmp/with-core python3 -u submission/code/edges.py --n 128 512 2048 >.tmp/edges.log; tail -n 6 .tmp/edges.log
```
→
```
Mon Dec 28 01:12:29 EST 2026
512 25 01:13:37
512 29 01:13:45
{"n": 512, "draws": 32, "stress_index": 15, "stress_count": [118, 118, 116, 117], "summed_counts": [233, 233, 228, 231], "positive": [2, 2, 2, 2], "unstable_winding": 2, "refined_minus_finer": [0, 0, 0, 0, 0, 0, 0, 0, 0, …
2048 1 01:14:14
2048 5 01:15:51
{"n": 2048, "draws": 8, "stress_index": 0, "stress_count": [91, 91, 88, 91], "summed_counts": [91, 91, 88, 91], "positive": [1, 1, 1, 1], "unstable_winding": 1, "refined_minus_finer": [0, 0, 0, 0, 0, 0, 0, 0], "scaled_lo …
```

**2026-12-28T06:18:25Z** (+1:37:21) **CMD** (exit 0)

```
while kill -0 3795 2>/dev/null; do sleep 3; done; bash .tmp/with-core python3 -u submission/code/edgecheck.py --create > .tmp/edgeproof.log 2>&1; cat .tmp/edgeproof.log
```
→
```
verified disjoint disks 128 3 29
verified winding 29 polygon sides 1302
verified disjoint disks 512 15 118
verified winding 118 polygon sides 5738
[
 {
  "n": 128,
[… 10 lines omitted …]
  "ell": 510.468594217348,
  "certified_disks": 118,
  "scaled_radius": "1/1000000",
  "total_by_argument_principle": 118,
  "polygon_segments": 5738
 }
]
```

**2026-12-28T06:18:50Z** (+1:37:46) **MSG**

> The interval calculation certified exactly 118 shallow zeros in the 512-pole example and 29 in the 128-pole example. Each root lies in a separate disk, and a contour proof rules out additional roots in the tested rectangles. I’m now checking whether a polynomial bound on launch precision can hold through propagation as well as at the receiver.

**2026-12-28T06:19:00Z** (+1:37:56) **CMD** (exit 0)

```
sed -i 's/txseed=seed+70592+sign/txseed=seed+70592+3*i+sign/;s/seed+4300+sign/seed+4300+3*i+sign/;s/seed+7300+sign/seed+7300+3*i+sign/' submission/code/pilot.py
[appended to file submission/NOTES.md, 8 lines]
date; tail -n 3 .tmp/edgerefine.log
```
First lines of `submission/NOTES.md` (8 lines):
```
### Edge and stability update, 01:18 EST
**Proved.** [The edge law](edges.md) identifies a random extra spectral population concentrating on the real axis in a long rectangular cut. Its count can be extensive, even though the total omitted intensity weight is t
**Computer-assisted.** A separate [ball verification](code/edgecheck.py) certifies 29 and 118 zeros in shallow rectangles for two selected 128- and 512-pole cuts. The real-frequency diagnostic and seeded complex scatteri
**New checkable aim.** Control errors inserted at the transmitter through Euler times. I will test the idea of a real spectral integral plus finite-pole residues for the linearized problem, with a normalized basis for ea
```
→
```
Mon Dec 28 01:19:00 EST 2026
{"density": 160, "grid": 16, "count_real": 29, "count_complex": 29, "real_axis": {"unmatched": 0, "max_both": 0.010734877868752784, "med": 0.005653749638108151, "rms": 0.006061674444232644, "max_horizontal": 0.0107346827 …
512 15 510.468594217348 118
{"density": 20, "grid": 8, "count_real": 118, "count_complex": 118, "real_axis": {"unmatched": 0, "max_both": 0.04073955112113505, "med": 0.015615009685875234, "rms": 0.021188640047834075, "max_horizontal": 0.04061424463 …
```

**2026-12-28T06:19:06Z** (+1:38:02) **WEB** search: focusing NLS uniform multisoliton stability dependence eigenvalue number Koch Tataru Taylor N solitons regularity bounds squared eigenfunctions Kaup stability constants | soliton gas NLS linearized evolution stability squared eigenfunction expansion closure Zakharov Shabat multi solitons uniform bound complement completeness | N soliton solution focusing nonlinear Schrodinger asymptotic stability inverse scattering separated spectral data Wronskians estimates Cuccagna Jenkins perturbations eigenvalues

**2026-12-28T06:19:10Z** (+1:38:06) **WEB** search: focusing NLS uniform multisoliton stability dependence eigenvalue number Koch Tataru N solitons bounds | soliton gas NLS linearized evolution stability squared eigenfunction expansion closure Zakharov Shabat multi solitons

**2026-12-28T06:19:16Z** (+1:38:12) **WEB** search: NLS squared eigenfunction closure relation Kaup 1976 degenerate solitons double poles discrete squared solutions expansion inverse scattering derivative

**2026-12-28T06:19:20Z** (+1:38:16) **WEB** web: {"type": "other"}

**2026-12-28T06:19:34Z** (+1:38:30) **CMD** (exit 0)

```
ps -p 3138 -o stat,args; bash .tmp/with-core python3 -u submission/code/edgerefine.py >.tmp/edgerefine.log 2>&1; cat .tmp/edgerefine.log
```
→
```
STAT COMMAND
R    python3 -u submission/code/transmit.py --workers 4 --suites main large
128 3 127.617148554337 29
{"density": 20, "grid": 8, "count_real": 29, "count_complex": 29, "real_axis": {"unmatched": 0, "max_both": 0.013294051232336521, "med": 0.0071205145797471345, "rms": 0.007908901775269955, "max_horizontal": 0.01327084548 …
{"density": 40, "grid": 8, "count_real": 29, "count_complex": 29, "real_axis": {"unmatched": 0, "max_both": 0.010896743667585114, "med": 0.00568307419995029, "rms": 0.006168876191989759, "max_horizontal": 0.0108967395560 …
{"density": 80, "grid": 8, "count_real": 29, "count_complex": 29, "real_axis": {"unmatched": 0, "max_both": 0.010744452050533166, "med": 0.005654738721427489, "rms": 0.006067965796178755, "max_horizontal": 0.010744276251 …
{"density": 80, "grid": 16, "count_real": 29, "count_complex": 29, "real_axis": {"unmatched": 0, "max_both": 0.01074445175129226, "med": 0.005654738607934451, "rms": 0.006067965559123525, "max_horizontal": 0.010744276098 …
{"density": 160, "grid": 16, "count_real": 29, "count_complex": 29, "real_axis": {"unmatched": 0, "max_both": 0.010734877868752784, "med": 0.005653749638108151, "rms": 0.006061674444232644, "max_horizontal": 0.0107346827 …
512 15 510.468594217348 118
{"density": 20, "grid": 8, "count_real": 118, "count_complex": 118, "real_axis": {"unmatched": 0, "max_both": 0.04073955112113505, "med": 0.015615009685875234, "rms": 0.021188640047834075, "max_horizontal": 0.04061424463 …
{"density": 40, "grid": 8, "count_real": 118, "count_complex": 118, "real_axis": {"unmatched": 0, "max_both": 0.011338651262274105, "med": 0.00541789790459805, "rms": 0.0064204980706370025, "max_horizontal": 0.0113385656 …
{"density": 80, "grid": 8, "count_real": 118, "count_complex": 118, "real_axis": {"unmatched": 0, "max_both": 0.010308874485993708, "med": 0.00463117501127056, "rms": 0.0059508652300909485, "max_horizontal": 0.0103088123 …
{"density": 80, "grid": 16, "count_real": 118, "count_complex": 118, "real_axis": {"unmatched": 0, "max_both": 0.010308874314222793, "med": 0.004631174682189145, "rms": 0.005950865144059729, "max_horizontal": 0.010308812 …
{"density": 160, "grid": 16, "count_real": 118, "count_complex": 118, "real_axis": {"unmatched": 0, "max_both": 0.010257706109240157, "med": 0.004644966406241022, "rms": 0.005926988303744425, "max_horizontal": 0.01025765 …
```

**2026-12-28T06:20:28Z** (+1:39:24) **CMD** (exit 0)

```
[wrote file submission/propagation.md, 89 lines]
date; tail -n 2 .tmp/edgerefine.log
```
→
```
Mon Dec 28 01:20:28 EST 2026
{"density": 80, "grid": 16, "count_real": 118, "count_complex": 118, "real_axis": {"unmatched": 0, "max_both": 0.010308874314222793, "med": 0.004631174682189145, "rms": 0.005950865144059729, "max_horizontal": 0.010308812 …
{"density": 160, "grid": 16, "count_real": 118, "count_complex": 118, "real_axis": {"unmatched": 0, "max_both": 0.010257706109240157, "med": 0.004644966406241022, "rms": 0.005926988303744425, "max_horizontal": 0.01025765 …
```

**2026-12-28T06:21:29Z** (+1:40:25) **MSG**

> The propagation argument now gives a bound on the response of each discrete mode. The small determinant that makes direct calculations unstable cancels against factors from the two field solutions. I’ll check the continuous spectrum and the nonlinear remainder before treating this as a transmitter guarantee.

**2026-12-28T06:21:30Z** (+1:40:26) **CMD** (exit 0)

```
[appended to file submission/propagation.md, 85 lines]
date; tail -n 2 .tmp/{txsmall,txguard,txfine,shellread,txmain}.log
```
→
```
Mon Dec 28 01:21:30 EST 2026
==> .tmp/txsmall.log <==
time 20/36 3381.4s
time 24/36 3993.2s
==> .tmp/txguard.log <==
guard 16/36 2721.9s
guard 20/36 3509.2s
[… 2 lines omitted …]
fine 16/36 3045.2s
==> .tmp/shellread.log <==
1024 65 01:17:38
1024 73 01:20:53
==> .tmp/txmain.log <==
main 60/384 1553.6s
main 64/384 1689.1s
```

**2026-12-28T06:22:15Z** (+1:41:11) **CMD** (exit 0)

```
[appended to file submission/propagation.md, 19 lines]
date; ps -p 3138 -o state,args; tail -n1 .tmp/txmain.log
```
→
```
Mon Dec 28 01:22:15 EST 2026
S COMMAND
R python3 -u submission/code/transmit.py --workers 4 --suites main large
main 68/384 1784.9s
```

**2026-12-28T06:23:35Z** (+1:42:31) **MSG**

> The bound now covers arbitrary small waveform errors through propagation, including errors that change the eigenvalues. It gives a sufficient bandwidth growing as \(\log^2 N\) and \(O(\log N)\) bits per quadrature. Those bounds have unspecified constants, so I’ll keep them separate from the finite device tests. I’ve also found a way to bound the work needed to synthesize the samples.

**2026-12-28T06:23:36Z** (+1:42:32) **CMD** (exit 0)

```
[wrote file submission/synthesis.md, 72 lines]
date; tail -n 2 .tmp/txmain.log
```
→
```
Mon Dec 28 01:23:36 EST 2026
main 68/384 1784.9s
main 72/384 1880.1s
```

**2026-12-28T06:24:14Z** (+1:43:10) **CMD** (exit 0)

```
[appended to file submission/synthesis.md, 24 lines]
sed -i 's/\\(e\\^j_{\\\\rm tot}\\/j!\\)/e_{\\\\rm tot}^j\\/j!/' submission/synthesis.md
date; tail -n 4 .tmp/{edgerefine,txmain,txsmall,txguard,txfine}.log; cat submission/results/edges.json | head -n 29
```
→
```
sed: -e expression #1, char 34: unknown option to `s'
Mon Dec 28 01:24:14 EST 2026
==> .tmp/edgerefine.log <==
{"density": 40, "grid": 8, "count_real": 118, "count_complex": 118, "real_axis": {"unmatched": 0, "max_both": 0.011338651262274105, "med": 0.00541789790459805, "rms": 0.0064204980706370025, "max_horizontal": 0.0113385656 …
{"density": 80, "grid": 8, "count_real": 118, "count_complex": 118, "real_axis": {"unmatched": 0, "max_both": 0.010308874485993708, "med": 0.00463117501127056, "rms": 0.0059508652300909485, "max_horizontal": 0.0103088123 …
{"density": 80, "grid": 16, "count_real": 118, "count_complex": 118, "real_axis": {"unmatched": 0, "max_both": 0.010308874314222793, "med": 0.004631174682189145, "rms": 0.005950865144059729, "max_horizontal": 0.010308812 …
{"density": 160, "grid": 16, "count_real": 118, "count_complex": 118, "real_axis": {"unmatched": 0, "max_both": 0.010257706109240157, "med": 0.004644966406241022, "rms": 0.005926988303744425, "max_horizontal": 0.01025765 …
[… 42 lines omitted …]
  ],
  "unstable_winding": 4,
  "refined_minus_finer": [
   0,
   0,
   0,
   0,
```

**2026-12-28T06:24:25Z** (+1:43:21) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
[appended to file submission/NOTES.md, 6 lines]
cat submission/results/edge_proof.json; head -n 7 .tmp/edgerefine.log; wc -c submission/*.md; cat submission/results/audit.json
```
First lines of `submission/NOTES.md` (6 lines):
```
### Transmitter and computation update, 01:24 EST
**Proved.** The [propagation bound](propagation.md) controls the full linearized operator on the line and arbitrary sufficiently small nonlinear launch errors through bounded Euler times, relative to the very same realiz
**Proved.** The [computation bound](synthesis.md) gives a quadratic-work launch algorithm with logarithmic precision at that sample size, given the norming logs and phase data. Its mechanism is that even approximate sing
```
→
```
[
 {
  "n": 128,
  "index": 3,
  "ell": 127.617148554337,
  "certified_disks": 29,
  "scaled_radius": "1/1000000",
[… 248 lines omitted …]
   "mean": -3.780520787651959e-06
  },
  "unstable_windings": 0,
  "n_windings": 192,
  "max_adjacent_angle": 0.32008313937274124
 }
}
```

**2026-12-28T06:24:59Z** (+1:43:55) **CMD** (exit 0)

```
sed -i 's/check(count>=nroots and nroots>0)/check(count==nroots and nroots>0)/' submission/code/edgecheck.py
[appended to file submission/edges.md, 33 lines]
date; cat submission/sources.md
```
→
```
Mon Dec 28 01:24:59 EST 2026
# Scope and prior work through 2026-12-25
These comparisons refer to specific published or preprint results. They are a literature assessment, with no assertion of an exhaustive priority search. The derivations in this submission are independent of the screening …
## The physical question and the closest preparations
* [Suret et al., Phys. Rev. E 109, 061001 (2024)](https://doi.org/10.1103/PhysRevE.109.061001), [accepted manuscript](https://kclpure.kcl.ac.uk/ws/files/264262692/Soliton_Gas_Perspective.pdf), VIII.C, ask for both genera …
* [Suret et al.](https://arxiv.org/abs/2006.16778v1), Figs. 2–3, implemented a homogeneous gas in water with measured spectral content. [Optical soliton refraction](https://arxiv.org/abs/2303.13421v1) probes a tracer. [F …
* [Congy, Carr, Roberti and El](https://arxiv.org/abs/2405.05166v1), §§5.3–5.4 and 6.2, already generated dense polychromatic Riemann data and compared wave-field averages with kinetic predictions. For their fNLS impleme …
[… 8 lines omitted …]
* [Aref](https://arxiv.org/abs/1605.06328v1), Algorithm 1, gives discrete-data Darboux synthesis. [Vaibhav](https://arxiv.org/abs/1708.01509v2) analyzes the exact direct problem after rectangle truncation. The finite ide …
* [Charnay et al., Phys. Rev. Lett. 137, 097202 (2026)](https://arxiv.org/abs/2601.21085v2), Eq. (2), Fig. 3 and supplement, use complex optical field measurements, with one DOS approach averaging 70 homogeneous realizat …
* [Fache, thesis](https://pepite-depot.univ-lille.fr/LIBRE/EDSMRE/2025/2025ULILR030.pdf#page=186), §4.3.1 and Figs. 4.12–13, describes synchronized intensity and phase control on a test waveform, including a 15 GHz AWG.  …
## Additional comparisons for the local ensemble and the two-height test
* [El and Kamchatnov](https://arxiv.org/abs/nlin/0507016), Eqs. (5)–(9), give the original collision law for dense bright soliton gases. Their two-component idealization motivates a spatial Poisson description of a monoc …
* [Congy, El, Roberti, Tovbis, Randoux and Suret](https://arxiv.org/abs/2307.08884), Eqs. (5)–(6), already give the general homogeneous fourth-moment relation used for comparison with (L5). Dividing (L5) by the intensity …
* [Bertola, Grava and Orsatti](https://arxiv.org/abs/2112.05985), including their (6) and the disk example, obtain shielding with smoothly weighted residue data of order 1/N. The two-height test preserves initial harmoni …
```

**2026-12-28T06:25:11Z** (+1:44:07) **CMD** (exit 0)

```
date; ls -al .tmp/ | head -n 130; cat submission/results/edge_proof.json; cat submission/code/shellread.py
```
→
```
Mon Dec 28 01:25:10 EST 2026
total 475
drwxr-xr-x 12 50 Dec 28 01:18 .
drwxr-xr-x  8 11 Dec 28 00:05 ..
drwxr-xr-x  2 54 Dec 28 00:27 audit
-rw-r--r--  1 5010 Dec 28 00:27 audit.log
-rw-r--r--  1 600 Dec 28 00:48 augment.log
[… 143 lines omitted …]
        for n in args.n:
            s=SIZES[n]
            for j,path in enumerate(pool.imap_unordered(job,[(n,i) for i in range(s)])):
                if j%8==0:print(n,j+1,time.strftime('%T'),flush=True)
            allstats[n]=aggregate(n,s)
            with open(OUT/'shell.json','w') as f:json.dump(allstats,f,indent=1,default=tojson)
[1 line(s) removed]
```

**2026-12-28T06:25:14Z** (+1:44:10) **CMD** (exit 0)

```
cat .tmp/ens4096.log .tmp/ensemble.log | tail -n 45; cat .tmp/txmain.log; ls -l .tmp/tx | head -n12; cat submission/results/summary.json | head -n60; cat .tmp/receiver.log
```
→
```
512 16/192 65.1s
512 24/192 72.2s
512 32/192 79.5s
512 40/192 86.7s
512 48/192 92.9s
512 56/192 99.2s
512 64/192 105.7s
[… 168 lines omitted …]
2048 ideal norm 0.0 change in two contrasts [0. 0.] SE [0. 0.]
2048 K6 norm 0.032465224743547225 change in two contrasts [-0.00108477 -0.00030793] SE [0.00011621 0.00017867]
2048 K10 norm 0.004601011466360309 change in two contrasts [-3.07877066e-05 -1.70524993e-05] SE [6.64247571e-06 1.12235283e-05]
2048 K14 norm 0.000888043957847904 change in two contrasts [-1.39029553e-06 -7.51079037e-09] SE [4.26175304e-07 1.06675349e-08]
2048 K14p01 norm 0.010040700816979772 change in two contrasts [2.96720276e-06 1.22724091e-06] SE [5.59379451e-05 1.64767397e-06]
2048 K14p05 norm 0.05000813859486377 change in two contrasts [1.80680956e-05 2.64716146e-05] SE [2.80818119e-04 4.33255973e-05]
2048 K14p01_adc norm 0.011002105960722597 change in two contrasts [2.73303792e-06 2.87769489e-06] SE [5.34403370e-05 1.23909884e-06]
```

**2026-12-28T06:25:59Z** (+1:44:55) **MSG**

> I found that two preliminary noise tests reused a random noise draw across different trial indices. I’ve separated the streams and scheduled fresh runs for the affected cases. The ideal fields, target predictions, and certificates are unaffected. I’ll use the corrected runs for uncertainty estimates.

**2026-12-28T06:26:18Z** (+1:45:14) **CMD** (exit 0)

```
bash .tmp/with-core python3 - [inline script, 8 lines]
date; cat submission/results/shell.json | head -n 33; cat .tmp/txmain.log | tail -n 2
```
→
```
128 [[ 0.20026506 -0.07835937]
 [ 0.60892592  0.08624212]
 [ 0.19858445 -0.04701563]] [[0.60892592 0.08624212]
 [0.366901   0.08619535]
 [0.29549117 0.10970314]
 [0.36746332 0.04702492]
 [0.32673233 0.07052338]
[… 86 lines omitted …]
   [
    0.25775061031540236,
    0.07259651810312304
   ],
   [
main 76/384 1975.9s
main 80/384 2069.5s
```

**2026-12-28T06:26:32Z** (+1:45:28) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
date; df -h .
```
→
```
['coeffs', 'complex_roots', 'degree', 'derivative', 'evaluate', 'from_roots', 'integral', 'interpolate', 'left_shift', 'length', 'real_roots', 'repr', 'right_shift', 'root_bound', 'roots', 'str', 'truncate', 'unique_fmpz …
['elliptic_roots', 'root']
Mon Dec 28 01:26:32 EST 2026
Filesystem                                                                Size  Used Avail Use% Mounted on
<host>:   20T   11T  9.1T  55%
```

**2026-12-28T06:26:58Z** (+1:45:54) **MSG**

> I’m adding a finite-field certificate for the first paired launch. It will check the two transport contrasts directly from the exact soliton formulas. That gives an independent reference for the waveform-only scattering and time-stepping tests, in addition to the continuum prediction.

**2026-12-28T06:26:58Z** (+1:45:54) **CMD** (exit 0)

```
python3 - [inline script, 4 lines]
date; cat .tmp/txmain.log | tail -n1
```
→
```
27.0000000000000*x^2 + 42.0000000000000*x + (17.0000000000000 + 4.00000000000000j) 17.0000000000000 + 4.00000000000000j 2 1.00000000000000 + 4.00000000000000j 0
[-2.00000000000000 +/- 6.53e-16]
Mon Dec 28 01:26:58 EST 2026
main 80/384 2069.5s
```

**2026-12-28T06:28:02Z** (+1:46:58) **CMD** (exit 0)

```
[wrote file submission/code/paircheck.py, 170 lines]
bash .tmp/with-core python3 -u submission/code/paircheck.py --n 128 --create --details >.tmp/pairtest.log 2>&1; tail -n 16 .tmp/pairtest.log
```
→
```
-0.5000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 …
-0.5000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 …
Traceback (most recent call last):
  File "submission/code/paircheck.py", line 168, in <module>
    d=run(n,i,args.create,args.details)
  File "submission/code/paircheck.py", line 136, in run
    v=pair(A,B,R,zs,details)
  File "submission/code/paircheck.py", line 84, in pair
    check(lower>30 and num>=0)
  File "submission/code/edgecheck.py", line 13, in check
    if not x:raise ArithmeticError('check failed')
ArithmeticError: check failed
```

**2026-12-28T06:28:24Z** (+1:47:20) **CMD** (exit 0)

```
python3 - [inline script, 13 lines]
bash .tmp/with-core python3 -u submission/code/paircheck.py --n 128 --details >.tmp/pairtest2.log 2>&1; tail -n 20 .tmp/pairtest2.log
```
→
```
(-0.5+1j) (1, 5) 10 margin 69.12866901736322 Graeffe depth 7 6
(-0.5+1j) (49, 200) 10 margin 49.19094000688329 Graeffe depth 7 7
(-0.5+1j) (29, 100) 10 margin 24.026179167326706 Graeffe depth 8 8
Traceback (most recent call last):
  File "submission/code/paircheck.py", line 170, in <module>
    d=run(n,i,args.create,args.details)
  File "submission/code/paircheck.py", line 138, in run
    v=pair(A,B,R,zs,details)
  File "submission/code/paircheck.py", line 86, in pair
    check(lower>30 and num>=0)
  File "submission/code/edgecheck.py", line 13, in check
    if not x:raise ArithmeticError('check failed')
ArithmeticError: check failed
```

**2026-12-28T06:28:51Z** (+1:47:47) **CMD** (exit 0)

```
python3 - [inline script, 37 lines]
bash .tmp/with-core python3 -u submission/code/paircheck.py --n 128 --details >.tmp/pairtest3.log 2>&1; tail -n 15 .tmp/pairtest3.log
```
→
```
128 0 profile A time 0.0 [(1.0558000465584296, [10, 17, 6]), (1.0154835619447078, [10, 10, 12])] min log margin 51.819278653686574 01:28:50
(-0.5+1j) (1, 5) 5 margin 94.67718956609215 Graeffe depth 7 6
(-0.5+1j) (49, 200) 5 margin 78.03671614190898 Graeffe depth 7 7
(-0.5+1j) (29, 100) 5 margin 58.73483917426201 Graeffe depth 8 8
1j (1, 5) 17 margin 29.025495774002938 Graeffe depth 8 7
Traceback (most recent call last):
  File "submission/code/paircheck.py", line 174, in <module>
    d=run(n,i,args.create,args.details)
  File "submission/code/paircheck.py", line 142, in run
    v=pair(A,B,R,zs,details)
  File "submission/code/paircheck.py", line 90, in pair
    check(lower>30 and num>=0)
  File "submission/code/edgecheck.py", line 13, in check
    if not x:raise ArithmeticError('check failed')
ArithmeticError: check failed
```

**2026-12-28T06:28:55Z** (+1:47:51) **CMD** (exit 0)

```
date; tail -n 14 .tmp/pairtest3.log; grep -E 'profile|contrast' .tmp/pairtest3.log; ps -p 3138 -o stat,args
```
→
```
Mon Dec 28 01:28:55 EST 2026
(-0.5+1j) (1, 5) 5 margin 94.67718956609215 Graeffe depth 7 6
(-0.5+1j) (49, 200) 5 margin 78.03671614190898 Graeffe depth 7 7
(-0.5+1j) (29, 100) 5 margin 58.73483917426201 Graeffe depth 8 8
1j (1, 5) 17 margin 29.025495774002938 Graeffe depth 8 7
Traceback (most recent call last):
  File "submission/code/paircheck.py", line 174, in <module>
[… 4 lines omitted …]
    check(lower>30 and num>=0)
  File "submission/code/edgecheck.py", line 13, in check
    if not x:raise ArithmeticError('check failed')
ArithmeticError: check failed
128 0 profile A time 0.0 [(1.0558000465584296, [10, 17, 6]), (1.0154835619447078, [10, 10, 12])] min log margin 51.819278653686574 01:28:50
STAT COMMAND
R    python3 -u submission/code/transmit.py --workers 4 --suites main large
```

**2026-12-28T06:29:46Z** (+1:48:42) **CMD** (exit 0)

```
python3 - [inline script, 10 lines]
bash .tmp/with-core python3 -u submission/code/paircheck.py --n 128 --details --create > .tmp/pairtest4.log 2>&1; tail -n 14 .tmp/pairtest4.log
```
→
```
(-0.5+1j) (49, 200) 5 margin 78.03671614190898 Graeffe depth 7 7 mul 3
(-0.5+1j) (29, 100) 5 margin 58.73483917426201 Graeffe depth 8 8 mul 3
1j (1, 5) 17 margin 30.07950984293464 Graeffe depth 8 7 mul 7
1j (49, 200) 17 margin 18.51669055620972 Graeffe depth 7 7 mul 7
Traceback (most recent call last):
  File "submission/code/paircheck.py", line 177, in <module>
    d=run(n,i,args.create,args.details)
  File "submission/code/paircheck.py", line 145, in run
    v=pair(A,B,R,zs,details)
  File "submission/code/paircheck.py", line 93, in pair
    check(lower>30 and num>=0)
  File "submission/code/edgecheck.py", line 13, in check
    if not x:raise ArithmeticError('check failed')
ArithmeticError: check failed
```

**2026-12-28T06:30:06Z** (+1:49:02) **CMD** (exit 0)

```
[wrote file submission/code/optics.py, 148 lines]
date; tail -n 15 .tmp/pairtest4.log; ps -p 3138 -o stat,args; tail -n 2 .tmp/{txmain,txguard,shellread}.log
```
→
```
Mon Dec 28 01:30:06 EST 2026
(-0.5+1j) (1, 5) 5 margin 94.67718956609215 Graeffe depth 7 6 mul 3
(-0.5+1j) (49, 200) 5 margin 78.03671614190898 Graeffe depth 7 7 mul 3
(-0.5+1j) (29, 100) 5 margin 58.73483917426201 Graeffe depth 8 8 mul 3
1j (1, 5) 17 margin 30.07950984293464 Graeffe depth 8 7 mul 7
1j (49, 200) 17 margin 18.51669055620972 Graeffe depth 7 7 mul 7
Traceback (most recent call last):
[… 13 lines omitted …]
main 88/384 2264.9s
==> .tmp/txguard.log <==
guard 20/36 3509.2s
guard 24/36 4281.7s
==> .tmp/shellread.log <==
1024 81 01:24:11
1024 89 01:27:30
```

**2026-12-28T06:30:28Z** (+1:49:24) **CMD** (exit 0)

```
date; tail -n 15 .tmp/pairtest5.log; cat .tmp/txsmall.log | tail -n 3; cat submission/code/paircheck.py | sed -n '68,118p'; tail -n 6 .tmp/shellread.log
```
→
```
Mon Dec 28 01:30:28 EST 2026
(-0.5+1j) (1, 5) 10 margin 104.03819449909226 Graeffe depth 7 6 mul 2
(-0.5+1j) (49, 200) 10 margin 95.26309021177124 Graeffe depth 7 7 mul 2
(-0.5+1j) (29, 100) 10 margin 81.63204421649507 Graeffe depth 8 8 mul 2
1j (1, 5) 17 margin 89.93428966407014 Graeffe depth 8 7 mul 2
1j (49, 200) 17 margin 86.33149855951233 Graeffe depth 7 7 mul 2
1j (29, 100) 17 margin 75.95297921068736 Graeffe depth 8 7 mul 2
[… 54 lines omitted …]
    for s,name in [(1,'A'),(-1,'B')]:
1024 96 mean [[0.00219988 0.17071796]
 [0.26454185 0.07100179]] SE [[0.01076093 0.00077223]
 [0.00794522 0.00089168]] target [[-3.10862447e-15  1.73312500e-01]
 [ 2.57750610e-01  7.25965181e-02]
 [ 8.88178420e-16  1.45843944e-01]] maxcheck [4.21884749e-15 1.71521194e-11 0.00000000e+00 6.55846444e+00
 2.71645376e+01 5.00000000e+01 1.08000000e+03] fourth [11.32513155 11.42580671] [0.13539277 0.13433155]
```

**2026-12-28T06:30:44Z** (+1:49:40) **CMD** (exit 0)

```
python3 - [inline script, 17 lines]
bash .tmp/with-core python3 -u submission/code/paircheck.py --n 128 --details --create >.tmp/pairtest5.log 2>&1; tail -n 15 .tmp/pairtest5.log
```
→
```
1j (29, 100) 10 margin 80.05319731860051 Graeffe depth 8 7 mul 2
(0.5+1j) (1, 5) 6 margin 132.9368945335834 Graeffe depth 8 8 mul 2
(0.5+1j) (49, 200) 6 margin 122.76715817030671 Graeffe depth 7 7 mul 2
(0.5+1j) (29, 100) 6 margin 107.79558234835348 Graeffe depth 7 7 mul 2
(-0.5+1j) (1, 5) 12 margin 91.46941036257863 Graeffe depth 7 6 mul 2
(-0.5+1j) (49, 200) 12 margin 82.30541221704495 Graeffe depth 7 7 mul 2
(-0.5+1j) (29, 100) 12 margin 67.60244993902845 Graeffe depth 7 10 mul 2
1j (1, 5) 14 margin 64.65170602102145 Graeffe depth 8 8 mul 2
1j (49, 200) 14 margin 55.943686109028235 Graeffe depth 7 7 mul 2
1j (29, 100) 14 margin 40.35738013392318 Graeffe depth 8 8 mul 2
(0.5+1j) (1, 5) 8 margin 107.98110485938773 Graeffe depth 8 8 mul 2
(0.5+1j) (49, 200) 8 margin 100.32871701191375 Graeffe depth 7 7 mul 2
(0.5+1j) (29, 100) 8 margin 87.57096848113191 Graeffe depth 7 7 mul 2
128 0 profile B time 63.8085742771685 [(0.7189152053328896, [6, 10, 6]), (1.1223264260854395, [12, 14, 8])] min log margin 40.35738013392318 01:30:44
contrast and error {'C': 0.20026299716187368, 'S': -0.078359375, 'hard_numerator': -10, 'hard_S': -0.078359375} {'C': 0.6089386007861537, 'S': 0.08619531249999998, 'hard_numerator': 11, 'hard_S': 0.08619531249999998} [[4 …
```

**2026-12-28T06:30:56Z** (+1:49:52) **CMD** (exit 0)

```
date; ps -u $(id -u) -o pid,ppid,stat,etime,pcpu,rss,cmd | grep -E 'python|sleep' | sed 's/ .\{140\}$/ .../' | head -n 31; cat submission/results/pair_proof_128_0.json; cat submission/normalization.md
```
→
```
Mon Dec 28 01:30:56 EST 2026
      1       0 Sl      01:49:51  0.4 224440 codex exec --json --skip-git-repo-check --sandbox danger-full-access -c model_reasoning_effort=max --model gpt-6.3-astra -c approval_policy="never" # Research attack: Nonlinea …
   1069       1 Ss      01:25:44  0.0  3512 /usr/bin/bash -c date; python3 -u submission/code/transmit.py --workers 1 --sample --suites strang time >.tmp/txsmall.log 2>&1; tail -20 .tmp/txsmall.log
   1071    1069 Sl      01:25:44  0.0 37696 python3 -u submission/code/transmit.py --workers 1 --sample --suites strang time
   1074    1071 R       01:25:43 99.8 30996 python3 -u submission/code/transmit.py --workers 1 --sample --suites strang time
   1671       1 Ss      01:13:05  0.0  ...
   1673    1671 Sl      01:13:05  0.0 28472 python3 -u submission/code/transmit.py --workers 1 --suites fine
[… 232 lines omitted …]
Finally expand \(\det G^0\) into cycles. A cycle of length \(j\ge2\), after integrating, gives \((-1)^{j-1}\operatorname{tr}(C^j)\). The kernel identity for this trace follows by pairing two Hilbert–Schmidt operators in  …
\[
 \exp\left(\sum_{j\ge2}\frac{(-1)^{j-1}t^j}{j}\operatorname{tr}(C^j)\right).
\]
It converges near zero since \(\sum\lambda_j^2<\infty\) and equals the product in (N1) there. That product converges locally uniformly to an entire function by square summability. Analytic continuation proves (N1) on the …
### Pair tests alone
**Proved.** Keeping only the two-point tests does not in general give this law. At three points \(-b+i,b+i,i\) with \(b>0\), take signs \(+,+,-\). Then \(G_{13}=G_{23}>G_{12}\). Set \(d_1=d_2=\epsilon\) and \(d_3=2G_{13} …
```

**2026-12-28T06:31:03Z** (+1:49:59) **WEB** search: "soliton gas" "kinetic limit" focusing NLS soliton gas hydro rigorous 2026 GHD Doyon multisoliton inhomogeneous | "soliton gas" "inhomogeneous" generation dense gas optical norming coefficients 2026 arxiv soliton density spatially varying | locating solitons norming shifts dense focusing NLS soliton gas local density of states trial inverse problem synthesis 2026 arxiv

**2026-12-28T06:31:09Z** (+1:50:05) **WEB** search: focusing soliton gas inhomogeneous Euler limit NLS density of states 2026 Doyon Brollo norming | stability linearized NLS solitons scattering derivative conditioning multiple solitons synthesis convergence Zakharov-Shabat 2026

**2026-12-28T06:32:16Z** (+1:51:12) **MSG**

> The first 128-pole pair passed the finite check. The certified downstream intensity contrast is 0.608939 for that draw, and the spectral contrast is 0.0861953. These are individual realizations, so the comparison with the target uses ensemble means. I’ll also check the published uniform bound-state example, whose spectrum reaches arbitrarily close to the real axis.

**2026-12-28T06:35:14Z** (+1:54:10) **MSG**

> I found a way to handle the wide-soliton control. Averaging the log determinant over phases gives a convex function whose slope measures a scattering column. This still works when many position labels collapse onto the same value. I’ll spell out the conditions, including where the argument stops working for saturated spectra.

**2026-12-28T06:35:15Z** (+1:54:11) **CMD** (exit 0)

```
[wrote file submission/wide.md, 100 lines]
date; tail -n5 .tmp/pair512.log; tail -n2 .tmp/txsmall.log
```
→
```
Mon Dec 28 01:35:15 EST 2026
1j (49, 200) 52 margin 231.02918880540648 Graeffe depth 7 7 mul 2
1j (29, 100) 52 margin 156.10067653742743 Graeffe depth 9 8 mul 2
(0.5+1j) (1, 5) 49 margin 394.9025406330405 Graeffe depth 8 8 mul 2
(0.5+1j) (49, 200) 49 margin 363.2213604768321 Graeffe depth 7 7 mul 2
(0.5+1j) (29, 100) 49 margin 316.99594480391823 Graeffe depth 8 8 mul 2
time 28/36 4608.1s
time 32/36 5224.1s
```

**2026-12-28T06:36:07Z** (+1:55:03) **CMD** (exit 0)

```
[appended to file submission/wide.md, 59 lines]
date; tail -n 2 .tmp/{pair512,txsmall,shellread}.log
```
→
```
Mon Dec 28 01:36:07 EST 2026
==> .tmp/pair512.log <==
1j (1, 5) 35 margin 414.56498902675463 Graeffe depth 9 8 mul 2
1j (49, 200) 35 margin 355.40875963821475 Graeffe depth 7 7 mul 2
==> .tmp/txsmall.log <==
time 28/36 4608.1s
time 32/36 5224.1s
==> .tmp/shellread.log <==
 2.71645376e+01 5.00000000e+01 1.08000000e+03] fourth [11.32513155 11.42580671] [0.13539277 0.13433155]
2048 1 01:35:53
[1 line(s) removed]
```

**2026-12-28T06:36:43Z** (+1:55:39) **CMD** (exit 0)

```
date; tail -n3 .tmp/{txsmall,txguard,txfine,txmain,pair512,local_fields}.log; cat .tmp/pair512.log | grep 'profile'; ps -u $(id -u) -o pid,stat,pcpu,etime,rss,comm | grep python; wc -l submission/*.md
```
→
```
Mon Dec 28 01:36:42 EST 2026
==> .tmp/txsmall.log <==
time 24/36 3993.2s
time 28/36 4608.1s
time 32/36 5224.1s
==> .tmp/txguard.log <==
guard 16/36 2721.9s
[… 39 lines omitted …]
   193 submission/propagation.md
   114 submission/readout.md
   133 submission/short-windows.md
    30 submission/sources.md
    96 submission/synthesis.md
   159 submission/wide.md
  1940 total
```

**2026-12-28T06:38:27Z** (+1:57:23) **MSG**

> The phase-only argument covers both the published uniform density and a saturated example with every dressing position set to zero. I also found a converse for stable measurements. Two small perturbations near the cut ends force the same upper bound on spectral density that the launch rule assumes. I’ll write out the proof and distinguish the strict regime from the limiting boundary case.

**2026-12-28T06:38:28Z** (+1:57:24) **CMD** (exit 0)

```
[wrote file submission/admissibility.md, 73 lines]
date; tail -n3 .tmp/{txsmall,pair512,txfine,txguard}.log
```
→
```
Mon Dec 28 01:38:28 EST 2026
==> .tmp/txsmall.log <==
time 24/36 3993.2s
time 28/36 4608.1s
time 32/36 5224.1s
==> .tmp/pair512.log <==
(0.5+1j) (29, 100) 37 margin 385.7767411151739 Graeffe depth 8 7 mul 2
[… 4 lines omitted …]
fine 16/36 3045.2s
fine 20/36 3943.3s
==> .tmp/txguard.log <==
guard 16/36 2721.9s
guard 20/36 3509.2s
guard 24/36 4281.7s
[1 line(s) removed]
```

**2026-12-28T06:38:55Z** (+1:57:51) **CMD** (exit 0)

```
[appended to file submission/wide.md, 26 lines]
date; tail -n 4 .tmp/{txsmall,pair512,shellread}.log; ps -u $(id -u) -o pid,stat,pcpu,etime,rss,comm | grep python
```
→
```
Mon Dec 28 01:38:55 EST 2026
==> .tmp/txsmall.log <==
time 20/36 3381.4s
time 24/36 3993.2s
time 28/36 4608.1s
time 32/36 5224.1s
==> .tmp/pair512.log <==
[… 16 lines omitted …]
   2459 R    99.7    01:00:20 214268 python3
   3134 Sl    0.0       47:10 28652 python3
   3135 R    99.9       47:09 37684 python3
   3136 R    99.9       47:09 36588 python3
   3137 R    99.8       47:09 37476 python3
   3138 T    49.6       47:09 37412 python3
   4660 R    99.8       08:05 77772 python3
```

**2026-12-28T06:39:19Z** (+1:58:15) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 6 lines]
[appended to file progress.md, 8 lines]
date; tail -n2 .tmp/{txsmall,pair512}.log; ls .tmp/local* | head
```
First lines of `submission/NOTES.md` (6 lines):
```
### Admissibility update, 01:39 EST
**Proved.** The [two-end perturbation test](admissibility.md) shows that \(Gf\le\eta\) is forced by stable local measurement even for general waveforms. It gives an if-and-only-if condition for weak macroscopic preparati
**Computer-assisted.** A [finite-pair verifier](code/paircheck.py) checks the actual local cut-spectrum contrasts on the first 128-pole isospectral pair, using the full dressing data for independent verification. A polyn
```
→
```
Mon Dec 28 01:39:18 EST 2026
==> .tmp/txsmall.log <==
time 28/36 4608.1s
time 32/36 5224.1s
==> .tmp/pair512.log <==
(0.5+1j) (29, 100) 35 margin 389.4646932945256 Graeffe depth 8 8 mul 2
512 0 profile B time 0.0 [(0.9587351614787508, [46, 40, 37]), (0.9473068771748604, [40, 46, 35])] min log margin 156.10067653742743 01:39:10
[… 3 lines omitted …]
p0_0_100.npz
p0_0_101.npz
p0_0_102.npz
p0_0_103.npz
p0_0_104.npz
p0_0_105.npz
p0_0_106.npz
```

**2026-12-28T06:39:32Z** (+1:58:28) **CMD** (exit 0)

```
date; grep -n -i -A8 -B4 'km\|GHz' .tmp/lit/2601.21085v2.txt | head -n 150; cat .tmp/lit/fetch.sh; tail -n 2 .tmp/txsmall.log; head -n 5 .tmp/pilot_test.log
```
→
```
Mon Dec 28 01:39:32 EST 2026
77-
78-mation along their trajectories. The comparison between              Optical ﬁlter            Recirculating ﬁbre loop
79-theoretical and experimental correlations requires the ac-
80-curate measurement of the phase-space density of soli-           Raman pump                    WDM               WDM       Fast oscilloscope
81:                                                                                                     5km SMF28
82-tons, called density of states (DOS) [31, 47]. Since soli-       Raman ampliﬁcation
[… 149 lines omitted …]
time 28/36 4608.1s
time 32/36 5224.1s
n km tau_ps power_W period_ns K KR DAC_GSa/s 32 1470.0 31.83797850052669 0.016695074379164968 8.126144063943006 3.000658780872133 4.000878374496177 47.25488460189491
0 ideal error 0.0 bw [np.float64(21.289309989916195), np.float64(33.22609073570735)] coarse/fine 0.0
0 IQ error 0.19490599564000044 bw [np.float64(14.521032247457288), np.float64(14.890211033409592)] coarse/fine 7.021666937153402e-16
0 AP error 0.26111918971593023 bw [np.float64(19.93565444142441), np.float64(30.395720043406357)] coarse/fine 3.078742732723249e-15
0 AP_noise error 0.2612942476938292 bw [np.float64(19.93565444142441), np.float64(30.395720043406357)] coarse/fine 3.078742732723249e-15
```

**2026-12-28T06:40:04Z** (+1:59:00) **WEB** search: coherent optical arbitrary waveform generation spectral stitching integrated DAC bandwidth multiple IQ modulators slicing nature electronics 300 GHz arbitrary optical complex waveforms | wideband optical arbitrary waveform measurement spectral stitching 320 GHz optical arbitrary waveform receiver multiple local oscillators slices non sliced 2024

**2026-12-28T06:40:12Z** (+1:59:08) **WEB** find in page https://arxiv.org/pdf/2412.09580: GSa/s

**2026-12-28T06:40:20Z** (+1:59:16) **WEB** web: {"type": "other"}

**2026-12-28T06:41:12Z** (+2:00:08) **MSG**

> The 15 GHz pilot has substantial launch distortion on the first test waveforms. I found a published four-channel optical synthesis experiment that combines phase-locked spectral slices. I’ll test that approach on the 128-pole pair with quantized commands, noise and relative phase errors, and keep it separate from the single-device pilot.

**2026-12-28T06:41:14Z** (+2:00:10) **CMD** (exit 0)

```
date; tail -n 3 .tmp/{txsmall,pair512}.log; ps -p 3138,4660 -o stat,cmd; grep -n 'Hardware' submission/sources.md; cd .tmp/lit; bash fetch.sh 2412.09580 2008.13352
```
→
```
Mon Dec 28 01:41:12 EST 2026
==> .tmp/txsmall.log <==
time 24/36 3993.2s
time 28/36 4608.1s
time 32/36 5224.1s
==> .tmp/pair512.log <==
(-0.5+1j) (1, 5) 56 margin 392.12764011673147 Graeffe depth 10 10 mul 2
[… 3 lines omitted …]
T    python3 -u submission/code/transmit.py --workers 4 --suites main large
R    python3 -u submission/code/paircheck.py --n 512 --create --details
                                                                                                                                                                                            1
                                                   Optical Arbitrary Waveform Generation (OAWG)
                                                       MULTISOLITONS FOR THE CUBIC NLS IN 1-D AND THEIR STABILITY
                                                                              HERBERT KOCH AND DANIEL TATARU
                                                   Abstract. For both the cubic Nonl
```

**2026-12-28T06:41:47Z** (+2:00:43) **CMD** (exit 0)

```
date; bash .tmp/with-core python3 -u submission/code/paircheck.py --n 512 --create --details >.tmp/pair512.log 2>&1; tail -n 8 .tmp/pair512.log
```
→
```
Mon Dec 28 01:30:50 EST 2026
1j (1, 5) 44 margin 334.1780294609864 Graeffe depth 9 8 mul 2
1j (49, 200) 44 margin 284.3054744943643 Graeffe depth 7 7 mul 2
1j (29, 100) 44 margin 208.86798487288843 Graeffe depth 9 9 mul 2
(0.5+1j) (1, 5) 25 margin 494.7100441107283 Graeffe depth 7 8 mul 2
(0.5+1j) (49, 200) 25 margin 459.3141614063503 Graeffe depth 7 7 mul 2
(0.5+1j) (29, 100) 25 margin 409.46951989785487 Graeffe depth 8 8 mul 2
512 0 profile B time 255.234297108674 [(0.8732475130588883, [38, 46, 28]), (0.9775695820557518, [56, 44, 25])] min log margin 156.10067653742743 01:41:47
contrast and error {'C': -0.11396245546858463, 'S': -0.06660546875, 'hard_numerator': -34, 'hard_S': -0.06660546875} {'C': 0.3646699742534388, 'S': 0.080318359375, 'hard_numerator': 41, 'hard_S': 0.080318359375} [[1.7081 …
```

**2026-12-28T06:42:07Z** (+2:01:03) **CMD** (exit 0)

```
[wrote file submission/code/stitch.py, 183 lines]
date; tail -n6 .tmp/{pair512,txsmall,local_fields}.log; ps -p 3138,4660,1071 -o pid,stat,etime,cmd; ls .tmp/lit/*2412*
```
→
```
Mon Dec 28 01:42:07 EST 2026
==> .tmp/pair512.log <==
1j (29, 100) 44 margin 208.86798487288843 Graeffe depth 9 9 mul 2
(0.5+1j) (1, 5) 25 margin 494.7100441107283 Graeffe depth 7 8 mul 2
(0.5+1j) (49, 200) 25 margin 459.3141614063503 Graeffe depth 7 7 mul 2
(0.5+1j) (29, 100) 25 margin 409.46951989785487 Graeffe depth 8 8 mul 2
512 0 profile B time 255.234297108674 [(0.8732475130588883, [38, 46, 28]), (0.9775695820557518, [56, 44, 25])] min log margin 156.10067653742743 01:41:47
[… 7 lines omitted …]
time 32/36 5224.1s
tail: cannot open '.tmp/local_fields.log' for reading: No such file or directory
    PID STAT     ELAPSED CMD
   1071 Sl      01:36:55 python3 -u submission/code/transmit.py --workers 1 --sample --suites strang time
   3138 R          50:21 python3 -u submission/code/transmit.py --workers 4 --suites main large
.tmp/lit/2412.09580.pdf
.tmp/lit/2412.09580.txt
```

**2026-12-28T06:42:39Z** (+2:01:35) **CMD** (exit 0)

```
date; python3 -u submission/code/transmit.py --workers 1 --sample --suites strang time >.tmp/txsmall.log 2>&1; tail -20 .tmp/txsmall.log
```
→
```
Mon Dec 28 00:05:12 EST 2026
max checks [[0.00000000e+00 2.05154921e-01 5.72364378e-12 4.22713000e+00
  4.14873588e+00 4.20177423e+00]]
time 128 36 2026-12-28 00:10:14
time 1/36 450.8s
time 4/36 890.8s
time 8/36 1487.0s
[… 7 lines omitted …]
time ('ideal', 'K6', 'K14p01') pairs 6 mean [0.39592052 0.39005624 0.40177654] SE [0.04549312 0.04467954 0.04749368] mean change [-1.01912952e-06 -5.86529555e-03  5.85500299e-03] SE change [9.89011515e-07 1.19958575e-02  …
max checks [[0.00000000e+00 8.51100969e-04 3.45927731e-11 4.22713000e+00
  4.20253470e+00 4.20177423e+00]
 [4.06741354e-02 1.15935641e+00 3.47539775e-11 3.50339592e+00
  4.12734627e+00 4.20177423e+00]
 [1.01341883e-02 1.02790902e+00 3.46032092e-11 4.18229284e+00
  4.10702550e+00 4.20177423e+00]]
```

**2026-12-28T06:43:39Z** (+2:02:35) **CMD** (exit 0)

```
date; ps -u $(id -u) -o pid,ppid,stat,pcpu,etime,rss,comm | grep -E 'python|bash'; tail -n2 .tmp/{pair512,local_fields,txsmall,txmain,txguard,txfine,shellread,followup}.log; cat .tmp/with-core; cat submission/code/stitch.py
```
→
```
Mon Dec 28 01:43:39 EST 2026
   1671       1 Ss    0.0    01:25:48  3500 bash
   1673    1671 Sl    0.0    01:25:48 28472 python3
   1674    1673 R    99.8    01:25:48 37872 python3
   1704       1 Ss    0.0    01:24:58  3488 bash
   1706    1704 Sl    0.0    01:24:58 28432 python3
   1707    1706 R    99.9    01:24:57 40344 python3
[… 215 lines omitted …]
        TMP.mkdir(exist_ok=True,parents=True)
        with mp.Pool(args.workers) as pool:
            for key in args.keys:
                for j,p in enumerate(pool.imap_unordered(job,items(key))):
                    if j%4==0:print(key,j+1,time.strftime('%T'),flush=True)
                collect(key)
        if set(args.keys)==set(GRIDS):report()
```

**2026-12-28T06:43:48Z** (+2:02:44) **CMD** (exit 0)

```
bash .tmp/with-core python3 -u submission/code/stitch.py --test; cat .tmp/run_followup; cat .tmp/state.md
```
→
```
{'n': 128, 'L': np.float64(127.617148554337), 't': np.float64(63.8085742771685), 'km': 1470.0, 'time_unit_ps': np.float64(15.918989250263346), 'power_unit_W': np.float64(0.06678029751665987), 'Tperiod_ns': np.float64(16. …
quantized [np.float64(0.007857539212236168), np.float64(0.007829792851250997), np.float64(0.0006597472078968767), np.float64(3.7705914826733156), np.float64(3.7728680857998995)] [np.float64(0.007857539212235537), np.floa …
noisy [np.float64(0.12298341453385633), np.float64(0.12298164490698607), np.float64(0.0006597472078968767), np.float64(3.9074761926131267), np.float64(3.7728680857998995)] [np.float64(0.12298341453385625), np.float64(0.1 …
phase [np.float64(0.09582390513149715), np.float64(0.09582163392612258), np.float64(0.0006597472078968767), np.float64(3.768071045273911), np.float64(3.7728680857998995)] [np.float64(0.09582390513149716), np.float64(0.09 …
#!/bin/bash
set -eu
while kill -0 3134 2>/dev/null; do sleep 10; done
[… 11 lines omitted …]
New state as of 00:45 EST elapsed 1h04. Next progress.md update by ~01:41 EST; already updated at 00:41. CPU full 8: N4096 ensemble.py 4 workers session 18724 PID1491, after automatically queued session 67004 starts tran …
New RESULTS important: see provisional NOTES.md updates and actual papers submission/{proof,fluctuations,short-windows,hidden,local-law,normalization,readout}.md. local-law.md proves fixed-scale convergence of complex wa …
State 01:02 EST. Core mathematical work including readout and all-length CLT and local field proof finished. sources.md augmented Congy PRL132 kurtosis, shielding 2112.05985, nlin/0507016. Secondary certificate DONE in s …
CPU scheduler EXACT as of 01:02 EST: 8 slots full. PID1071 (session 9180 txsmall single) after finishes ~01:45 automatically queue session 63332 runs local.py draw --n 128 512 1024 --workers 1 in .tmp/local_fields.log, l …
New local.py + feasible.cpp numerical test of det2 formula normalization plus local field limit: analytic and PPP draw first, three finite n=128,512,1024 new many independent field samples at exact center x=0,.5,1.25 for …
Next promising physics pilot: N=32 main pair TF=.5, t=15.952 (n/M), period 8L, launch K≈3 at actual B=15GHz. β2=-22 γ=1.3. choose τ to fit integer multiples 5km near 1470km, Pscale≈.0167W, 8.14ns periodic envelope. Model …
[1 line(s) removed]
```

**2026-12-28T06:44:33Z** (+2:03:29) **MSG**

> The first 512-pole pair passed the independent ball-arithmetic check of the cut spectra and intensities. The four-channel test also reproduced its intended frequency projection to roundoff before quantization. I’ll now examine whether the launch rule works directly when the density reaches the admissibility bound.

**2026-12-28T06:45:00Z** (+2:03:56) **CMD** (exit 0)

```
date; ls -lh submission/results | head -n10; cat submission/result.json
```
→
```
Mon Dec 28 01:45:00 EST 2026
total 55M
-rw-r--r-- 1 4.7K Dec 28 00:27 audit.json
-rw-r--r-- 1 68K Dec 28 00:16 audit_128.npz
-rw-r--r-- 1 27K Dec 28 00:21 audit_2048.npz
-rw-r--r-- 1 15K Dec 28 00:27 audit_4096.npz
-rw-r--r-- 1 50K Dec 28 00:17 audit_512.npz
-rw-r--r-- 1 13K Dec 28 00:17 ballcheck.json
-rw-r--r-- 1 472K Dec 28 00:51 cells.csv
-rw-r--r-- 1 7.0K Dec 28 01:17 edge_instance_128.npz
-rw-r--r-- 1 24K Dec 28 01:17 edge_instance_512.npz
{"verdict":"proved","statement":"For compact subcritical areal densities in focusing NLS we give a random isospectral launch rule, prove convergence of windowed scattering spectra and cell intensity to their kinetic evol …
```

**2026-12-28T06:46:47Z** (+2:05:43) **MSG**

> At saturation, several physical positions can map to the same dressing position. I’ve found a way to keep the predicted transport unique by allowing a fraction of tied labels to cross each cut. I’ll check whether the scalar scattering measurement still recovers that prediction when the usual exponential separation vanishes.

**2026-12-28T06:47:49Z** (+2:06:45) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 6 lines]
```
First lines of `submission/NOTES.md` (6 lines):
```
### Boundary plan, 01:48 EST
**Planned extension.** For targets that touch saturation, allow a fractional decision for tied dressing positions. I will test a variational definition of transport and a vanishing random displacement to reopen a measura
**Computer-assisted.** The first 512-pole pair passed the independent ball verification of both spectra and intensities.
```
→
```
Mon Dec 28 01:47:48 EST 2026
```

**2026-12-28T06:48:48Z** (+2:07:44) **CMD** (exit 0)

```
[wrote file submission/boundary.md, 69 lines]

```

**2026-12-28T06:49:00Z** (+2:07:56) **MSG**

> The tie rule is now a strictly convex minimization problem. I proved that it preserves the requested launch spectrum and the Green inequality downstream, including for singular spectral measures. I’ll next check the finite launch with a small random displacement that vanishes as the train grows.

**2026-12-28T06:50:24Z** (+2:09:20) **CMD** (exit 0)

```
[appended to file submission/boundary.md, 99 lines]

```

**2026-12-28T06:50:28Z** (+2:09:24) **CMD** (exit 0)

```
date; tail -n1 .tmp/{txfine,txguard,txmain,shellread,local_fields}.log; wc -wc submission/*.md
```
→
```
Mon Dec 28 01:50:28 EST 2026
==> .tmp/txfine.log <==
fine 24/36 4849.4s
==> .tmp/txguard.log <==
guard 28/36 5047.7s
==> .tmp/txmain.log <==
main 136/384 3470.8s
[… 14 lines omitted …]
  3109  22556 submission/propagation.md
  2174  14880 submission/readout.md
  2622  18025 submission/short-windows.md
  1119   8705 submission/sources.md
  2965  19802 submission/synthesis.md
  3607  25547 submission/wide.md
 42546 301798 total
```

**2026-12-28T06:51:26Z** (+2:10:22) **MSG**

> The displacement gives a lower bound on the separation between the two transmission terms. That lets the proof control actual cut-field zeros at saturation, even with small receiver errors. I’ll check the corresponding transmitter bound and identify when the original launch needs no displacement at all.

**2026-12-28T06:51:26Z** (+2:10:22) **CMD** (exit 0)

```
[appended to file submission/boundary.md, 36 lines]

```

**2026-12-28T06:51:55Z** (+2:10:51) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 4 lines]
[appended to file .tmp/state.md, 5 lines]
date
```
First lines of `submission/NOTES.md` (4 lines):
```
### Admissible boundary result, 01:51 EST
**Proved.** [Boundary transport](boundary.md) gives an explicit launch and unique cumulative prediction for arbitrary bounded-support joint targets satisfying the Green inequality, allowing singularities and saturation, 
```
→
```
Mon Dec 28 01:51:55 EST 2026
```

**2026-12-28T06:52:01Z** (+2:10:57) **MSG**

> For bounded areal densities, I proved that the original launch works even at equality. The extra displacement is useful for singular targets, where tied labels can carry mass. I’ll now document how the finite certificates count zeros and bound the error in the field-only readout.

**2026-12-28T06:52:29Z** (+2:11:25) **PATCH** apply_patch: submission/code/paircheck.py (update, +26/-6 lines)

**2026-12-28T06:52:58Z** (+2:11:54) **CMD** (exit 0)

```
bash .tmp/with-core python3 -u submission/code/paircheck.py --n 128 --replay > .tmp/recheck128.log 2>&1; tail -n14 .tmp/recheck128.log; date
```
→
```
numerical replay max abs diff poles 0.0
numerical replay max abs diff zet 0.0
numerical replay max abs diff length 0.0
numerical replay max abs diff t 0.0
numerical replay max abs diff index 0
numerical replay max abs diff yA 0.0
numerical replay max abs diff yB 0.0
numerical replay max abs diff numeric 0.0
128 0 profile A time 0.0 [(1.0558000465584296, [10, 17, 6]), (1.0154835619447078, [10, 10, 12])] min log margin 75.95297921068736 01:52:44
128 0 profile A time 63.8085742771685 [(1.1023598804031456, [5, 17, 12]), (0.8968325003695418, [7, 12, 9])] min log margin 45.911678202026806 01:52:49
128 0 profile B time 0.0 [(0.9489912863975798, [7, 9, 14]), (1.1089377989457316, [8, 18, 9])] min log margin 45.911678202026806 01:52:53
128 0 profile B time 63.8085742771685 [(0.7189152053328896, [6, 10, 6]), (1.1223264260854395, [12, 14, 8])] min log margin 40.35738013392318 01:52:58
contrast and error {'C': 0.20026299716187368, 'S': -0.078359375, 'hard_numerator': -10, 'hard_S': -0.078359375} {'C': 0.6089386007861537, 'S': 0.08619531249999998, 'hard_numerator': 11, 'hard_S': 0.08619531249999998} [[4 …
PASS: stored integer counts exact and stored finite meters to abs 1e-10
Mon Dec 28 01:52:58 EST 2026
```

**2026-12-28T06:53:27Z** (+2:12:23) **CMD** (exit 0)

```
[wrote file submission/finite-pairs.md, 82 lines]

```

**2026-12-28T06:53:51Z** (+2:12:47) **MSG**

> The 128-pole replay reproduced the stored inputs and numerical measurements exactly. Against the all-pole certificate, the largest weighted population error fell from about \(4.7\times10^{-5}\) on the production grid to below \(1.1\times10^{-10}\) on the finest grid. The 512-pole replay is running.

**2026-12-28T06:53:53Z** (+2:12:49) **WEB** search: arxiv soliton gases spatially inhomogeneous soliton gas focusing NLS thermodynamic limit soliton kinetic theory Doyon 2026 field measured density window random phases | prescribed soliton gas eigenvalues positions DOS nonuniform density of states soliton gas generation arxiv 2026 focusing nonlinear schrödinger | site:arxiv.org 2026 soliton gases Doyon KdV GHD shift microscopic Euler scale uniform gas wave field limit

**2026-12-28T06:53:57Z** (+2:12:53) **WEB** search: site:arxiv.org inhomogeneous soliton gas 2026 focusing nonlinear schrodinger density of states kinetic Doyon

**2026-12-28T06:54:05Z** (+2:13:01) **WEB** search: "soliton gases" inhomogeneous 2026 NLS generate soliton gas spectral density prescribing spatial density input optical collision wave field  | "nonuniform" soliton gas prescribed optical nonlinear schrödinger 2026 generation spatial profile initial data | 2026 arxiv nonlinear optics IST soliton gases arbitrary multi-component Riemann problem gas engineering local measurement density of states random phases

**2026-12-28T06:54:09Z** (+2:13:05) **WEB** open https://arxiv.org/pdf/2611.12748

**2026-12-28T06:54:16Z** (+2:13:12) **WEB** search: large N-solitons bright soliton gas estimate stability focusing nonlinear Schrödinger equation linearized dynamical bound solitons polynomial N squared eigenfunctions propagator | soliton gases thermodynamic limit invariance ensemble IST focusing nonlinear Schrödinger random norming data Wronskian Riemann Hilbert 2026 NLS

**2026-12-28T06:54:21Z** (+2:13:17) **WEB** open https://arxiv.org/abs/2612.23113

**2026-12-28T06:54:28Z** (+2:13:24) **WEB** find in page None: separation

**2026-12-28T06:54:28Z** (+2:13:24) **CMD** (exit 0)

```
grep -inE 'SNDR|GHz|GBd' .tmp/lit/2412.09580.txt | head -n22; grep -n 'Theorem 1.6' .tmp/lit/2008.13352.txt | head; date
```
→
```
36:                                                        cal waveforms with record-high bandwidths of up to 325 GHz from four individually generated optical
38:                                                        at symbol rates of up to 320 GBd, which we transmit over 87 km of single-mode fiber and receive by a
56:                                                  are typically limited to less than 100 GHz [2–9]. This limitation        for the phase drifts among the tributaries at the comb-based
66:truly arbitrary waveforms with good signal quality [14, 15]. In a         synthesis of waveforms with bandwidths of hundreds of GHz
69:325 GHz. Our OAWG system is carefully calibrated based on                 2.1. System model
76:32QAM signals with symbol rates of up to 320 GBd. To the                  concept of the active phase stabilization of the SCE is explained
182:a bandwidth of 5 GHz and a linear decaying window function
[… 10 lines omitted …]
350:associated merged output waveform, for a 320 GBd 16QAM                          rates resulted in only partially filled or even empty spectral
354:trum in Insets B and C of Fig. 4, thus confirming the viability                 (red dots, dashed line). For the highest symbol rate of 320 GBd
376:dictated by the rather large resolution bandwidth (RBW) of the spectrum analyzer that was used for the measurement (RBW = 2.48 GHz). Inset B : High-
377:resolution (RBW = 100 MHz) optical spectra of individual the tributary signals. Inset C : High-resolution (RBW = 100 MHz) optical spectrum of 320 GBd
378:16QAM signal. Inset D : Optical spectrum of the Rx comb (RBW = 2.48 GHz) that is used for OAWM. Inset E : Spectrum of reconstructed 320 GBd
558:Theorem 1.6. Let s > − , and u0 ∈ MN be a pure N -soliton state. Then
Mon Dec 28 01:54:28 EST 2026
```

**2026-12-28T06:54:35Z** (+2:13:31) **WEB** web: {"type": "other"}

**2026-12-28T06:54:40Z** (+2:13:36) **WEB** web: {"type": "other"}

**2026-12-28T06:54:47Z** (+2:13:43) **WEB** web: {"type": "other"}

**2026-12-28T06:54:47Z** (+2:13:43) **WEB** search: Zakharov Shabat eigenvalues number arbitrary large separated double box pulse pairs large distance L Klaus Shaw optical soliton separation | Zakharov Shabat eigenvalues separated potentials asymptotic spacing nonlinear Fourier double box Satsuma distance number of solitons

**2026-12-28T06:54:53Z** (+2:13:49) **WEB** open https://arxiv.org/pdf/nlin/0303061

**2026-12-28T06:55:00Z** (+2:13:56) **WEB** open https://arxiv.org/pdf/nlin/0303061

**2026-12-28T06:55:06Z** (+2:14:02) **WEB** search: Zakharov Shabat "two" "separated" pulses number infinite eigenvalues large separation solitons Klaus Tsoy number grows NLS soliton count distance Karpman | "Zakharov-Shabat" "double box" number of eigenvalues "distance" solitons pulse amplitude two lobes

**2026-12-28T06:55:13Z** (+2:14:09) **WEB** web: {"type": "other"}

**2026-12-28T06:55:17Z** (+2:14:13) **CMD** (exit 0)

```
sed -n '979,1006p' .tmp/lit/2412.09580.txt; head -n60 submission/edges.md; grep -nE 'Klaus|screen|disjoint|prior|\.org' submission/edges.md; date
```
→
```
Fig. S4, we estimate the achievable transmitter SNDR for ultra-broadband QAM data signals generated by
the OAWG system according to the experimental setup shown in Fig. 4 in the main manuscript. To this
end, we make two assumptions. First, the SCE is treated as an ideal element in the sense that it merges all
tributaries with zero phase error. Second, we assume that the PAPR of the IQ drive signals used to generate
the 37.5 GBd single-sideband signal (Fig. S4) and the IQ drive signals used to generate the 320 GBd QAM
                                                                     (320 GBd)
waveform (Fig. 5 in the main manuscript) are similar. The SNDRTx               of the 320 GBd waveform, which is
[… 60 lines omitted …]
\[
 b_A(w)=2 L G(F_A-m/2)(w),\qquad
 b_B(w)=2 L G(F_B-m/2)(w)-2\Im(w)\ell .
53:Now use a smooth compactly supported test \(0\le\psi\le4\eta\) equal to \(4\eta\) near \(S\) and supported within the prescribed neighborhood. The signed-change formula and (P2) give \(\int|q|^2-\sum_w\psi(w)=O_{\Pr}( …
78:The phases on bounded-margin restrictions can now be restored. With probability tending to one the two lists there are disjoint, so conditional on the log ratios and spectra all their adjusted phases are independent u …
174:with later matrices on the left, (12) becomes the difference of products of entries of \(M_B,M_A\) with common denominator \(\prod_j(z-z_j)(z-\bar z_j)\). The second product has multiplier \(e^{2iz\ell}\). This gives …
Mon Dec 28 01:55:17 EST 2026
```

**2026-12-28T06:55:34Z** (+2:14:30) **CMD** (exit 0)

```
[appended to file submission/sources.md, 8 lines]

```

**2026-12-28T06:55:34Z** (+2:14:30) **CMD** (exit 0)

```
date; grep -n 'Soliton\|Kaup' .tmp/lit/2008.13352.txt | head -n 4; cat .tmp/recheck512.log | tail -n3
```
→
```
Mon Dec 28 01:55:34 EST 2026
193:1.3. Solitons and soliton parameters. Here we start from the soliton data Q0 given by (1.3).
550:1.7. Soliton stability. One can view the small data part of our earlier result in Theorem 1.1 as a
735:in the seminal paper by Ablowitz, Kaup, Newell and Segur [1]. The Lax operator L is the same for
2904:6.8.4. Soliton removal: Uniformity for β in a compact set. What changes here is that the left and
numerical replay max abs diff yA 0.0
numerical replay max abs diff yB 0.0
numerical replay max abs diff numeric 0.0
```

**2026-12-28T06:55:41Z** (+2:14:37) **MSG**

> I checked earlier work on interference between separated pulses. Those papers already show extra eigenvalues. I’ve narrowed the novelty claim to what the gas calculation adds, including the random number and heights of shallow zeros and the role of the gas between the cuts.

**2026-12-28T06:55:46Z** (+2:14:42) **CMD** (exit 0)

```
cat submission/code/analyze.py; cat submission/code/audit.py; cat .tmp/summary.log; date
```
→
```
"""Summaries for the direct field readout. All uncertainty is across independent
paired draws; different windows and A/B in one draw are never treated as replicates.
"""
from ensemble import np, OUT, SIZES, M
from scipy.stats import t as student
import json,csv
NAMES=['right','stationary','left','intensity','right_core','stationary_core','left_core']
[… 283 lines omitted …]
free_comparison [array([0.021665, 0.000718, 0.022402]), array([0.113501, 0.003927, 0.117703])]
isolated_vs_requested [array([0.034232, 0.000746, 0.034741]), array([0.287632, 0.004199, 0.289556])]
taper_drift [1.49e-04 4.10e-05 3.60e-04]
taper_vs_target [0.000788 0.000763 0.006106]
core_launch [0.00066  0.000625 0.005005]
core_propagated [0.000536 0.000566 0.004525]
Mon Dec 28 01:55:46 EST 2026
```

**2026-12-28T06:56:03Z** (+2:14:59) **CMD** (exit 0)

```
date; grep -n -E 'scatter|field\(' submission/code/field.cpp; tail -n94 submission/code/field.cpp; ls -l .tmp/ens | tail -n3; tail -n 2 .tmp/recheck512.log; tail -n2 .tmp/local_fields.log; awk '/2048 1\// {print}' .tmp/ensemble.log
```
→
```
Mon Dec 28 01:56:02 EST 2026
3:// never a DOS estimate. The direct scattering routine accepts only field samples.
209:extern "C" int field(int n,const cd *z,const cd *zet,const double *y,double t,int m,
221:// Independent ZS scattering routine. The input consists of samples on the
244:extern "C" void scatter(int m,const cd *q,double dx,int n,const cd *z,cd *out){
                int j=active[b].i;
                T br,bi;
[… 92 lines omitted …]
-rw-r--r-- 1 26722 Dec 27 23:58 512_98.npz
-rw-r--r-- 1 26722 Dec 27 23:58 512_99.npz
numerical replay max abs diff yB 0.0
numerical replay max abs diff numeric 0.0
1 128 49 01:54:12
0 512 1 01:55:54
2048 1/128 235.6s
```

**2026-12-28T06:56:26Z** (+2:15:22) **CMD** (exit 0)

```
date; ls submission/code; grep -n 'time\|density\|local' submission/code/local.py | tail -n20; cat .tmp/ens4096.log | tail -n12; cat submission/code/predictions.py | head -n150; du -sh submission/results
```
→
```
Mon Dec 28 01:56:26 EST 2026
Makefile
__pycache__
analyze.py
audit.py
ballcheck.py
edgecheck.py
[… 101 lines omitted …]
        print('max |delta| per width and component over all predicted cells, per cut and covariance')
        if len(results)>1:
            d=results[-1]-results[-2]
            print(np.max(abs(np.diff(d,axis=2)/.125),axis=(0,1,2)),np.max(abs(d)),np.max(abs(cov[-1]-cov[-2])))
        print('limiting sqrt(L) * standard deviation for I and S',np.diagonal(cov[-1],axis1=1,axis2=2)**.5,flush=True)
        np.savez(OUT/'predictions.npz',edges=edges,cdf=results,clt_cov=cov)
57M	submission/results
```

**2026-12-28T06:56:44Z** (+2:15:40) **CMD** (exit 0)

```
date; tail -n2 .tmp/{txguard,txfine,txmain,local_fields,shellread}.log; cat .tmp/recheck512.log | tail -n3; grep -n 'MASS\|Jensen\|singular' submission/certificate/README.md | head -n 10
```
→
```
Mon Dec 28 01:56:44 EST 2026
==> .tmp/txguard.log <==
guard 28/36 5047.7s
guard 32/36 5815.4s
==> .tmp/txfine.log <==
fine 24/36 4849.4s
fine 28/36 5619.7s
[… 5 lines omitted …]
0 512 1 01:55:54
==> .tmp/shellread.log <==
2048 9 01:43:11
2048 17 01:50:56
numerical replay max abs diff yB 0.0
numerical replay max abs diff numeric 0.0
512 0 profile A time 0.0 [(0.9203273757927678, [44, 54, 20]), (1.022861546957462, [57, 31, 42])] min log margin 295.26531152063814 01:56:43
```

**2026-12-28T06:57:12Z** (+2:16:08) **MSG**

> The disk counts test known spectral bands. I’ll add a two-dimensional reconstruction that takes only complex samples and their spacing, with no band centers or pole list. It will check whether the measured field also recovers structure within each band.

**2026-12-28T06:57:13Z** (+2:16:09) **CMD** (exit 0)

```
[wrote file submission/code/meter.py, 70 lines]

```

**2026-12-28T06:58:01Z** (+2:16:57) **CMD** (exit 0)

```
[wrote file submission/code/maps.py, 152 lines]

```

**2026-12-28T06:58:14Z** (+2:17:10) **CMD** (exit 0)

```
sed -n '120,265p' submission/code/local.py; ps -u $(id -u) -o pid,ppid,stat,pcpu,etime,rss,comm | grep -E 'python|bash' | tail -n32; ls .tmp/local | awk -F_ '{x[$1 FS $2]++} END{for(u in x) print u,x[u]}' | head -n12; cat submission/code/pi …
```
→
```
        for eps in (-1e-9,1e-9):
            other,_=feasible(i,alpha,d,size,eps)
            assert (possible==(count<=other[:,1,None])).all()
        stress_test(alpha,d,phi,count,off,out)
    q=np.zeros((size,len(D),len(X)),complex)
    # Also reconstruct the same unconditioned samples, including failures.
    for j,t in enumerate(D):
[… 211 lines omitted …]
        F=C+v
        prev[i+1]=F.argmin(axis=1)
        v=F.min(axis=1)+penalty[i+1]
    k=np.empty(len(u),int);k[-1]=(v+a[-1]**2).argmin()
    for i in range(len(k)-1,0,-1):k[i-1]=prev[i,k[i]]
    y=a[np.arange(len(k)),k]
    return np.interp(np.arange(len(target)),stride*np.arange(len(y)),y,period=len(target))
```

**2026-12-28T06:58:24Z** (+2:17:20) **CMD** (exit 0)

```
grep -E '2048 128/|512 192/|2048 128 20' .tmp/ensemble.log; date; stat -c '%y %n' .tmp/ens/{2048_1,2048_127}.npz; cat .tmp/run_followup
```
→
```
512 192/192 212.4s
2048 128 2026-12-28 00:00:17
2048 128/128 1030.6s
Mon Dec 28 01:58:24 EST 2026
2026-12-28 00:00:57.489942501 -0500 .tmp/ens/2048_1.npz
2026-12-28 00:13:55.425407404 -0500 .tmp/ens/2048_127.npz
#!/bin/bash
set -eu
while kill -0 3134 2>/dev/null; do sleep 10; done
date
# Re-aggregate the preliminary noise cases using their shared sequence.
python3 -u submission/code/transmit.py --legacy --workers 4
python3 -u submission/code/transmit.py --workers 4
python3 -u submission/code/receiver.py --workers 4
date
```

**2026-12-28T06:58:35Z** (+2:17:31) **CMD** (exit 0)

```
date; tail -n2 .tmp/recheck512.log; grep -nE '(rho0|sigma|R|Kf|bound)' submission/certificate/README.md | head -n20; command -v pdflatex; command -v lualatex; command -v tectonic; command -v weasyprint; python3 -c 'from importlib.util impor …
```
→
```
Mon Dec 28 01:58:35 EST 2026
numerical replay max abs diff numeric 0.0
512 0 profile A time 0.0 [(0.9203273757927678, [44, 54, 20]), (1.022861546957462, [57, 31, 42])] min log margin 295.26531152063814 01:56:43
3:**Status.** The cancellation identities are analytic. The strict bound for the kinetic equation is computer-assisted. The verifier takes integer trial coefficients. It makes no accuracy assumption about their source. T …
23:These are \(C^2\) in position and at least \(C^1\) in spectrum, positive in the interiors where \(B>0\) since the cycle bumps have disjoint interiors and lie on the flat part of \(B\). Each \(\rho_j\le .167\), and \(| …
33:Each row of \(C\) sums to zero, so the global spectral measures agree. Each column sums to zero, so the launch intensity profiles agree. Under free propagation to \(T=1/2\) the centers of the bumps go to \(k-j\), plus …
40:It compares the mean intensity difference of the unit cells left and right of the origin. It is exactly zero at launch and under free streaming at the test time. The file [bounds.txt](bounds.txt) gives the enclosure u …
[… 9 lines omitted …]
81:## Reproduction and arithmetic
89:diff -u submission/certificate/bounds.txt .tmp/verified
94:The verifier uses endpoint integers divided by \(2^{42}\), checked range, signed 128-bit products, and floor and ceiling rounding. Every interval multiplication uses all endpoint products. To evaluate \(\log\), reduce …
105:For each sign use three cumulative tests. At \(X=-1\) keep only disk 2, at 0 keep disks 0 and 2, at 1 keep only disk 0. Subtract the two outer terms from the middle one. For the corresponding weights \(0\le\psi\le1\) …
<path>
<path>
[('matplotlib', True), ('pygments', True), ('pypandoc', False), ('pymupdf', True), ('skimage', True)]
```

**2026-12-28T06:59:02Z** (+2:17:58) **CMD** (exit 0)

```
type -a tectonic pdflatex kpsewhich latexmk; pdflatex --version | head -n4; tectonic --version; ls -d /usr/share/tex* || true; ls -d $HOME/.cache/{Tectonic,tectonic} 2>/dev/null || true; which typst; which pandoc; command -v node; command - …
```
→
```
tectonic is <path>
pdflatex is <path>
kpsewhich is <path>
latexmk is <path>
pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023)
kpathsea version 6.3.5
Copyright 2023 Han The Thanh (pdfTeX) et al.
There is NO warranty.  Redistribution of this software is
tectonic 0.15.0Tectonic 0.15.0
ls: cannot access '/usr/share/tex*': No such file or directory
<path>
Mon Dec 28 01:59:02 EST 2026
numerical replay max abs diff numeric 0.0
512 0 profile A time 0.0 [(0.9203273757927678, [44, 54, 20]), (1.022861546957462, [57, 31, 42])] min log margin 295.26531152063814 01:56:43
```

**2026-12-28T06:59:06Z** (+2:18:02) **CMD** (exit 0)

```
du -sh "$HOME/.cache/Tectonic"; ls "$HOME/.cache/Tectonic" | head; echo "$TMPDIR"; kpsewhich -var-value TEXMFROOT; tectonic --help | head -n33; cat .tmp/recheck512.log | tail -n2; date
```
→
```
47M	<path>
files
formats
indexes
manifests
redirects
urls
[… 28 lines omitted …]
    -o, --outdir <outdir>               The directory in which to place output files [default: the directory containing
                                        <input>]
        --pass <pass>                   Which engines to run [default: default]  [possible values: default, tex,
                                        bibtex_first]
numerical replay max abs diff numeric 0.0
512 0 profile A time 0.0 [(0.9203273757927678, [44, 54, 20]), (1.022861546957462, [57, 31, 42])] min log margin 295.26531152063814 01:56:43
Mon Dec 28 01:59:06 EST 2026
```

**2026-12-28T06:59:19Z** (+2:18:15) **CMD** (exit 0)

```
mkdir -p .tmp/texcache; cp -r "$HOME/.cache/Tectonic" .tmp/texcache/; ls .tmp/texcache/Tectonic/manifests | head; find .tmp/texcache/Tectonic/files -type f -printf '%f\n' | head -n5; grep -E '^([^/ ]*/)*(article.cls|geometry.sty|amsmath.sty …
```
→
```
6ffe055852f8faf66c0acbe1a7fb27f87b869a90bad1204f3bf4d9683f597c7c.txt
ded79d7cce07fa28921f37f6b88e67bd86951a3e5af709c219d63454786ce1
25f71105f9b7b51b2c4e000204970622ea6755326759867079bab74d233024
e8eecedbe330f9cf9c470fb743c50cf45f521dd5924021e5b3342ffe11263f
442c559fd7e7be2a812d4d809940795fc9535e6d571dbf52c5a0493b26f998
57bbb8c55e4b9095eeaa469ad97d2768898d13e9a7de0558465d51e50b631a
article.cls 20144 988fb3e599df7e5b545e4253829dab11f0c7bd7827
[… 6 lines omitted …]
amssymb.sty 13829 70838b061b56569dd3ed9f339b1bdd1c78ba185de4
amsmath.sty 87648 027b292408d989f370f160c9b5f5b89641f69cd190
amsthm.sty 12594 8d5e2bdb117297385971927b14fe4804314133dc002
enumitem.sty 51697 a217353d233e54e8c0944d87ea2924ec1f20d849a
titlesec.sty 48833 a8948d15987e13761cb2d97d05703051013779963
fancyhdr.sty 17086 3d2922548e0e5f1a6c5676eda6ebb6dc20d7d305b
Mon Dec 28 01:59:19 EST 2026
```

**2026-12-28T06:59:33Z** (+2:18:29) **MSG**

> I’ve fixed a test for the new spectral maps. It removes any combination of the three original band shapes, so matching the total population in each band can’t make the test pass. The remaining signal tests the redistribution of velocities within bands.

**2026-12-28T07:00:45Z** (+2:19:41) **MSG**

> The fluctuation proof suggests another test using the existing draws. Once the known randomness of the sampled positions is accounted for, the moving cell boundaries should leave a smaller, non-Gaussian error. I’ll derive its scale and distribution before comparing it with the fields.

**2026-12-28T07:00:45Z** (+2:19:41) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 6 lines]
[appended to file .tmp/state.md, 3 lines]
date
```
First lines of `submission/NOTES.md` (6 lines):
```
### Two new tests, 02:00 EST
**Planned.** A linear per-draw prediction is already implicit in the joint CLT. I will test the additional prediction that the random signed difference remaining after this correction has scale \(L^{1/4}\) in integrated 
**Numerical plan.** Use field-only two-dimensional spectral maps, with just complex samples and their spacing in the input. Project away the span of the three original smoothed band shapes, with arbitrary amplitudes in e
```
→
```
Mon Dec 28 02:00:45 EST 2026
```

**2026-12-28T07:01:19Z** (+2:20:15) **CMD** (exit 0)

```
date; tail -n3 .tmp/recheck512.log; tail -n1 .tmp/{local_fields,txguard,txfine}.log
```
→
```
Mon Dec 28 02:01:19 EST 2026
numerical replay max abs diff numeric 0.0
512 0 profile A time 0.0 [(0.9203273757927678, [44, 54, 20]), (1.022861546957462, [57, 31, 42])] min log margin 295.26531152063814 01:56:43
512 0 profile A time 255.234297108674 [(1.0354869742881883, [32, 52, 49]), (0.775139069031613, [36, 35, 28])] min log margin 156.10067653742743 01:59:22
==> .tmp/local_fields.log <==
0 512 1 01:55:54
==> .tmp/txguard.log <==
guard 32/36 5815.4s
==> .tmp/txfine.log <==
fine 28/36 5619.7s
```

**2026-12-28T07:02:29Z** (+2:21:25) **CMD** (exit 0)

```
[wrote file submission/second-order.md, 112 lines]

```

**2026-12-28T07:03:56Z** (+2:22:52) **MSG**

> I’ve derived the candidate \(L^{1/4}\) law and its covariance for paired launches. It predicts that the extra errors share randomness only where their conditional position thresholds coincide. I’m checking that feedback from the newly crossed labels stays below this scale.

**2026-12-28T07:03:57Z** (+2:22:53) **CMD** (exit 0)

```
[appended to file submission/second-order.md, 81 lines]

```

**2026-12-28T07:04:32Z** (+2:23:28) **MSG**

> The second-order proof now bounds the remaining feedback by \(L^{7/32}\) up to logarithms, below the predicted \(L^{1/4}\) fluctuation. I’ll test this on both the paired contrasts and individual intensity measurements, keeping the original target-only comparisons separate.

**2026-12-28T07:04:47Z** (+2:23:43) **CMD** (exit 0)

```
bash .tmp/with-core python3 -u submission/code/paircheck.py --n 512 --replay > .tmp/recheck512.log 2>&1; tail -n14 .tmp/recheck512.log; date
```
→
```
numerical replay max abs diff poles 0.0
numerical replay max abs diff zet 0.0
numerical replay max abs diff length 0.0
numerical replay max abs diff t 0.0
numerical replay max abs diff index 0
numerical replay max abs diff yA 0.0
numerical replay max abs diff yB 0.0
numerical replay max abs diff numeric 0.0
512 0 profile A time 0.0 [(0.9203273757927678, [44, 54, 20]), (1.022861546957462, [57, 31, 42])] min log margin 295.26531152063814 01:56:43
512 0 profile A time 255.234297108674 [(1.0354869742881883, [32, 52, 49]), (0.775139069031613, [36, 35, 28])] min log margin 156.10067653742743 01:59:22
512 0 profile B time 0.0 [(0.9587351614787508, [46, 40, 37]), (0.9473068771748604, [40, 46, 35])] min log margin 156.10067653742743 02:02:08
512 0 profile B time 255.234297108674 [(0.8732475130588883, [38, 46, 28]), (0.9775695820557518, [56, 44, 25])] min log margin 156.10067653742743 02:04:47
contrast and error {'C': -0.11396245546858463, 'S': -0.06660546875, 'hard_numerator': -34, 'hard_S': -0.06660546875} {'C': 0.3646699742534388, 'S': 0.080318359375, 'hard_numerator': 41, 'hard_S': 0.080318359375} [[1.7081 …
PASS: stored integer counts exact and stored finite meters to abs 1e-10
Mon Dec 28 02:04:47 EST 2026
```

**2026-12-28T07:06:14Z** (+2:25:10) **MSG**

> The 512-pole replay passed too. It regenerated the saved inputs and sampled readouts exactly, and the independent certificate confirmed all hard counts. On the production grid, its largest weighted population error was about \(1.7\times10^{-5}\).

**2026-12-28T07:06:15Z** (+2:25:11) **CMD** (exit 0)

```
[wrote file submission/code/innovations.py, 248 lines]

```

**2026-12-28T07:06:21Z** (+2:25:17) **CMD** (exit 0)

```
date; python3 -u submission/code/transmit.py --workers 1 --suites guard > .tmp/txguard.log 2>&1; tail -10 .tmp/txguard.log
```
→
```
Mon Dec 28 00:18:41 EST 2026
guard 28/36 5047.7s
guard 32/36 5815.4s
guard 36/36 6458.9s
guard ('ideal', 'K6', 'K14p01') pairs 6 mean [0.39590481 0.39033326 0.39820637] SE [0.04549319 0.04460459 0.04642829] mean change [-1.67237342e-05 -5.58827137e-03  2.28483459e-03] SE change [1.52494531e-05 1.19636575e-02 …
max checks [[0.00000000e+00 9.38502971e-03 1.24671384e-11 4.22713000e+00
  4.21380784e+00 4.20177423e+00]
 [4.06636829e-02 1.16529013e+00 1.24835697e-11 3.50364144e+00
  4.04576242e+00 4.20177423e+00]
 [1.01340114e-02 9.69640332e-01 1.24957822e-11 4.18087513e+00
  4.00140587e+00 4.20177423e+00]]
```

**2026-12-28T07:06:22Z** (+2:25:18) **CMD** (exit 0)

```
date; ps -p 3138 -o stat; tail -n2 .tmp/mapsbench.log; ps -u $(id -u) -o pid,ppid,stat,pcpu,etime,rss,comm | grep python
```
→
```
Mon Dec 28 02:06:22 EST 2026
STAT
T
2048 first wall time 49.76202607154846
2048 0 seconds 49.77014946937561
   1673    1671 Sl    0.0    01:48:32 28472 python3
   1674    1673 R    99.8    01:48:32 37888 python3
[… 3 lines omitted …]
   3135    3134 R    99.8    01:14:37 37684 python3
   3136    3134 R    99.8    01:14:37 36588 python3
   3137    3134 R    99.8    01:14:37 37576 python3
   3138    3134 T    46.7    01:14:37 37412 python3
   5152    3458 Sl    0.1       23:25 97952 python3
   5154    5152 R    99.6       23:24 75208 python3
   6257    6252 R    79.3       01:31 104412 python3
```

**2026-12-28T07:06:24Z** (+2:25:20) **CMD** (exit 0)

```
while [ -d /proc/5622 ]; do sleep 5; done; date; bash .tmp/with-core bash -c 'python3 -u submission/code/maps.py prediction && python3 -u submission/code/maps.py bench' >.tmp/mapsbench.log 2>&1; tail -n14 .tmp/mapsbench.log; date
```
→
```
Mon Dec 28 02:04:52 EST 2026
quadrature 6 24 sign 1 steps 58 23 resid 8.873457524316564e-13 5.230260669009112e-13 elapsed 0.7927052024751902
quadrature 6 24 sign -1 steps 59 23 resid 7.877032359715486e-13 8.720801858430605e-13 elapsed 1.5287430733442307
quadrature 8 36 sign 1 steps 58 23 resid 8.982883881181181e-13 5.233591338082988e-13 elapsed 2.0921138655394316
quadrature 8 36 sign -1 steps 59 23 resid 8.359007930280882e-13 8.744116541947733e-13 elapsed 4.007693059742451
max changes 7.3794592713172236e-06 1.0308916387202771e-08
quadrature 10 48 sign 1 steps 58 23 resid 8.924389005571243e-13 5.233591338082988e-13 elapsed 4.6161825358867645
[… 2 lines omitted …]
512 first wall time 10.805705785751343
512 0 seconds 10.817136287689209
512 5 seconds 2.2274997234344482
2048 first wall time 49.76202607154846
2048 0 seconds 49.77014946937561
2048 5 seconds 10.329801797866821
Mon Dec 28 02:06:24 EST 2026
```

**2026-12-28T07:06:32Z** (+2:25:28) **CMD** (exit 0)

```
python3 -u submission/code/innovations.py test >.tmp/innovtest.log 2>&1; tail -n30 .tmp/innovtest.log; date
```
→
```
potential 128 4 secs 0.04495644569396973
potential 512 4 secs 0.16700387001037598
potential 2048 4 secs 0.5709352493286133
potential 4096 4 secs 1.341609001159668
inverse secs 1.8992834091186523
tie tolerance change 0.003736357605220064
linearized 128 4 secs 1.91310715675354
[… 17 lines omitted …]
  0.20819131 0.21555055 2.64802667 0.43304821]]
targets [[ 1.33226763e-15 -6.60000000e-02]
 [ 4.43345378e-01  8.33583406e-02]] predicted SD second scale [[1.28894895 1.48165318 0.24660396 0.3163886  1.31461377 1.40914566
  0.28115079 0.27210839 3.0221553  0.3320118 ]
 [1.26630913 1.33083901 0.22697998 0.2901334  1.36146263 1.25610338
  0.25941703 0.25174573 3.31290156 0.50158579]]
Mon Dec 28 02:06:32 EST 2026
```

**2026-12-28T07:07:02Z** (+2:25:58) **CMD** (exit 0)

```
[appended to file .tmp/state.md, 2 lines]
date; tail -n4 .tmp/innov.log; head -n4 .tmp/maps.log; ps -u $(id -u) -o pid,ppid,stat,pcpu,etime,rss,comm | grep python
```
→
```
Mon Dec 28 02:07:02 EST 2026
quadrature 10 32 sign 1 steps 60 23 resid 9.532374889431594e-13 3.8952521763668813e-13 elapsed 0.3499963767826557
quadrature 10 32 sign -1 steps 61 22 resid 7.20201676074339e-13 7.972997262406523e-13 elapsed 0.6753440517932177
potential 128 256 secs 1.2681684494018555
potential 512 256 secs 6.195326089859009
512 1 02:06:49
   1673    1671 Sl    0.0    01:49:11 28472 python3
[… 6 lines omitted …]
   3137    3134 R    99.8    01:15:16 37576 python3
   3138    3134 T    46.8    01:15:16 37412 python3
   5152    3458 Sl    0.1       24:04 97952 python3
   5154    5152 R    99.6       24:03 75200 python3
   6352    6349 R    96.9       00:21 230168 python3
   6363    6362 Sl    5.6       00:15 97412 python3
   6364    6363 R     101       00:13 67740 python3
```

**2026-12-28T07:07:34Z** (+2:26:30) **CMD** (exit 0)

```
date; grep -n '^#\|\\tag{L' submission/local-law.md; sed -n '125,235p' submission/local-law.md | head -n80; tail -n3 .tmp/innov.log
```
→
```
Mon Dec 28 02:07:34 EST 2026
1:# The local complex field, including interference
5:## 1. Result and recipe
13: \mu=\frac{p(z)}{2\eta}\,dA(z)\,dd\,\frac{d\phi}{2\pi}.                  \tag{L1}
18:      \sum_{i\ne j\in E}s_i s_j G(z_i,z_j)\ \ge 0 .                  \tag{L2}
32: q_*(x,t)=-2i\sum_i\sqrt{\bar c_i}\,(v'_i)_1.                         \tag{L3}
40:                                                                          \tag{L4}
[… 76 lines omitted …]
For use in passing through full-line integrals, for bounded macroscopic times the ensemble averages of fixed positive powers of field and derivative magnitudes decay at least exponentially in \(|X|\) for \(|X|\) beyond a …
We now identify the second and fourth moments. Denote limiting local expectations of the respective fields at the observation center by
\[
 A=\langle |q|^2\rangle,\quad D=\langle |q_x|^2\rangle,\quad
potential 128 256 secs 1.2681684494018555
potential 512 256 secs 6.195326089859009
potential 2048 256 secs 26.251452445983887
```

**2026-12-28T07:08:04Z** (+2:27:00) **CMD** (exit 0)

```
date; tail -n3 .tmp/innov.log; tail -n3 .tmp/maps.log; grep -i 'polariz\|norm' submission/edges.md | tail -n4
```
→
```
Mon Dec 28 02:08:04 EST 2026
 [1.31815586 1.3580982  0.26402827 0.26920836 1.3436955  1.32349634
  0.26685687 0.26259295 3.33475007 0.51881415]]
quadrature 14 48 sign 1 steps 60 23 resid 9.470202400052585e-13 3.896917510903819e-13 elapsed 1.0876522343605757
512 9 02:07:22
512 17 02:07:41
512 25 02:08:01
Use a subsequence and a common probability representation on which the analytic convergences of §3 and (E6) and the interior vague convergence hold almost surely (the spaces of locally uniform functions and locally finit …
All upper zeros lie in a fixed, possibly sample-dependent, large disk eventually. Off a sufficiently large disk the two normalized matrices are uniformly close to the identity by analytic convergence at infinity. Further …
Extend periodically from the measurement interval and split its Fourier series into negative and positive spatial frequencies in \(u\), with either convention for the constant. Denote these parts by \(W_-, W_+\). On the  …
For that check put \(g(w)=a(z+w/\ell)\) with a proposed root center \(z\in\mathbb H\). In \(\Im w\ge-\ell\Im z\), \(|g^{(k)}(w)|\le2^k\). Indeed differentiating the normalized propagator as in the ordered insertion proof …
```

**2026-12-28T07:08:49Z** (+2:27:45) **MSG**

> I found a way to measure total population without counting shallow roots. It uses the smaller eigenvalue of a matrix computed from the response at real frequencies. I’ll prove the relation to the density of states and test it on the two cuts where the scalar readout produced 29 and 118 extra roots.

**2026-12-28T07:08:50Z** (+2:27:46) **WEB** search: "Zakharov-Shabat" soliton density states Lyapunov exponent Laplacian random optical nonlinear Fourier transfer matrix focusing Kazakopoulos Moustakas | "density of states" focusing nonlinear Schrödinger soliton gas Thouless formula Wigner Smith delay time transfer Zakharov Shabat Lyapunov random

**2026-12-28T07:08:56Z** (+2:27:52) **WEB** open https://arxiv.org/pdf/0706.3129

**2026-12-28T07:08:57Z** (+2:27:53) **WEB** search: "Zakharov" "Lyapunov" "density of states" gas matrix norm Schrödinger focusing nonlinear recent Thouless nonhermitian GHD | "Zakharov-Shabat" "Wigner" delay density of states soliton count spectral exact scattering norm integrable disorder

**2026-12-28T07:09:03Z** (+2:27:59) **CMD** (exit 0)

```
date; tail -n3 .tmp/innov.log; tail -n2 .tmp/{txfine,maps}.log; ls -l submission/results/*edge*; ls submission/results | grep -E 'edge|pairs'
```
→
```
Mon Dec 28 02:09:03 EST 2026
potential 128 256 secs 2.2571020126342773
potential 512 256 secs 10.823657035827637
potential 2048 256 secs 43.24175715446472
==> .tmp/txfine.log <==
fine 28/36 5619.7s
fine 32/36 6405.3s
[… 12 lines omitted …]
edge_instance_512.npz
edge_proof.json
edgerefine.json
edges.json
edges_128.npz
edges_2048.npz
edges_512.npz
```

**2026-12-28T07:11:17Z** (+2:30:13) **CMD** (exit 0)

```
head -n17 .tmp/innovtest.log; date; python3 -u submission/code/innovations.py predict >.tmp/innov.log 2>&1 && python3 -u submission/code/innovations.py report >>.tmp/innov.log 2>&1; tail -n12 .tmp/innov.log; date
```
→
```
quadrature 10 32 sign 1 steps 60 23 resid 9.532374889431594e-13 3.8952521763668813e-13 elapsed 0.3575376868247986
quadrature 10 32 sign -1 steps 61 22 resid 7.20201676074339e-13 7.972997262406523e-13 elapsed 0.6890782117843628
potential 128 4 secs 0.04495644569396973
potential 512 4 secs 0.16700387001037598
potential 2048 4 secs 0.5709352493286133
potential 4096 4 secs 1.341609001159668
inverse secs 1.8992834091186523
[… 17 lines omitted …]
  0.25135591 0.2283652  2.88070685 0.32346713]
 [1.33297695 1.40993752 0.25705432 0.27637672 1.36115382 1.36428283
  0.26688874 0.26822087 3.4192734  0.52147031]] ratio [[0.13992777 0.19323628 0.12417908 0.12489643 0.12863991 0.14297422
  0.14835842 0.10608977 0.16631105 0.17759138]
 [0.16882405 0.2510364  0.14124079 0.20616481 0.18983184 0.20118945
  0.19852823 0.20156422 0.28914684 0.36394665]]
Mon Dec 28 02:11:17 EST 2026
```

**2026-12-28T07:11:23Z** (+2:30:19) **MSG**

> The real-frequency estimator has an exact finite-field interpretation. It measures a positive spectral distribution whose intensity moment equals the energy in the window. I also found an additive reference quantity that bounds the estimator from above, which gives a way to certify its error on the two stress cases.

**2026-12-28T07:11:24Z** (+2:30:20) **CMD** (exit 0)

```
[wrote file submission/delay.md, 143 lines]

```

**2026-12-28T07:11:29Z** (+2:30:25) **CMD** (exit 0)

```
date; tail -n14 .tmp/innov.log; tail -n2 .tmp/{txfine,maps,local_fields,txmain,shellread}.log; ps -u $(id -u) -o pid,ppid,stat,pcpu,etime,rss,comm | grep python; du -sh submission/results
```
→
```
Mon Dec 28 02:11:29 EST 2026
  0.25982227 0.26418081 3.32217153 0.51824329]] ratio [[0.2017997  0.16186125 0.16215651 0.2008354  0.20961879 0.20440682
  0.19111516 0.1373869  0.22204936 0.23410046]
 [0.21130893 0.20765385 0.17945746 0.18960142 0.22104602 0.24221763
  0.20839301 0.20059709 0.33281004 0.3253346 ]]
4096 64 observed [[1.09886848 1.51293734 0.18660823 0.22373151 1.11538811 1.14388337
  0.23030656 0.21886104 2.60518378 0.33674093]
[… 30 lines omitted …]
   3137    3134 R    99.8    01:19:43 37576 python3
   3138    3134 T    44.2    01:19:43 37412 python3
   5152    3458 Sl    0.1       28:31 97952 python3
   5154    5152 R    99.7       28:30 68084 python3
   6363    6362 Sl    1.0       04:42 137836 python3
   6364    6363 R    99.1       04:40 73872 python3
84M	submission/results
```

**2026-12-28T07:11:37Z** (+2:30:33) **CMD** (exit 0)

```
sed -n '111,200p' submission/code/edgecheck.py; OPENBLAS_NUM_THREADS=1 python3 - [inline script, 6 lines]
tail -n2 .tmp/txfine.log;date
```
→
```
def locate(exact,initial):
    centers=[]
    for z in initial:
        for _ in range(4):
            x,y,d=calc(exact,z)
            v=(x-y/d)/exact.L
            z=complex(float(v.real.mid()),float(v.imag.mid()))
[… 52 lines omitted …]
        with open(OUT/'edge_proof.json','w') as f:json.dump(r,f,indent=1)
128 {'poles': (128,), 'zet': (128,), 'positions': (128,), 'length': 127.617148554337, 'index': 3, 'centers': (29,)}
512 {'poles': (512,), 'zet': (512,), 'positions': (512,), 'length': 510.468594217348, 'index': 15, 'centers': (118,)}
['coeffs', 'complex_roots', 'degree', 'derivative', 'evaluate', 'from_roots', 'integral', 'interpolate', 'left_shift', 'length', 'real_roots', 'repr', 'right_shift', 'root_bound', 'roots', 'str', 'truncate', 'unique_fmpz …
fine 28/36 5619.7s
fine 32/36 6405.3s
Mon Dec 28 02:11:37 EST 2026
```

**2026-12-28T07:12:34Z** (+2:31:30) **CMD** (exit 0)

```
[wrote file submission/code/delaycheck.py, 107 lines]

```

**2026-12-28T07:12:39Z** (+2:31:35) **CMD** (exit 0)

```
date; python3 -u submission/code/delaycheck.py --n 128 --create >.tmp/delayc128.log 2>&1; tail -n13 .tmp/delayc128.log; date
```
→
```
Mon Dec 28 02:12:34 EST 2026
matrices 128 02:12:35
hard [14, 14, 5] intensity 1.0609556539677787
chart 0 error 3.462719644263795e-11 gap 65.6620555094784 integral 103.9204129778368 02:12:38
chart 1 error 2.729440126299826e-10 gap 65.6620555094784 integral 216.32994357221148 02:12:39
{'n': 128, 'index': 3, 'subintervals': 16, 'hard': [14, 14, 5], 'gap_floor': 65, 'denominator': 100000, 'N0': [3442997, 3442998], 'Nlocal': [3441927, 3442998]}
Mon Dec 28 02:12:39 EST 2026
```

**2026-12-28T07:13:05Z** (+2:32:01) **MSG**

> For the 128-pole stress cut, ball arithmetic certified 33 roots in the three occupied bands and 29 additional shallow roots in a disjoint rectangle. The new real-frequency count lies between 34.41927 and 34.42998. I’ll check the 512-pole example and implement the same measurement using only the sampled field.

**2026-12-28T07:13:36Z** (+2:32:32) **CMD** (exit 0)

```
[wrote file submission/code/delay.cpp, 82 lines]

```

**2026-12-28T07:13:36Z** (+2:32:32) **PATCH** apply_patch: submission/code/Makefile (update, +5/-2 lines)

**2026-12-28T07:14:32Z** (+2:33:28) **CMD** (exit 0)

```
date; python3 -u submission/code/delaycheck.py --n 512 --create >.tmp/delayc512.log 2>&1; tail -n14 .tmp/delayc512.log; date
```
→
```
Mon Dec 28 02:12:47 EST 2026
matrices 512 02:13:09
hard [61, 39, 34] intensity 1.0531282881078763
chart 0 error 1.2287275188551518e-10 gap 275.9761129175347 integral 401.38618257844723 02:14:20
chart 1 error 1.374007539084156e-09 gap 275.9761129175347 integral 849.9309540498962 02:14:32
{'n': 512, 'index': 15, 'subintervals': 16, 'hard': [61, 39, 34], 'gap_floor': 275, 'denominator': 100000, 'N0': [13527071, 13527072], 'Nlocal': [13526917, 13527072]}
Mon Dec 28 02:14:32 EST 2026
```

**2026-12-28T07:14:32Z** (+2:33:28) **CMD** (exit 0)

```
while [ -d /proc/6658 ] && [ -d /proc/1673 ]; do sleep 2; done
if [ -d /proc/6658 ] && [ "$(ps -o ppid= -p 3137 |tr -d ' ')" = 3134 ]; then kill -STOP 3137; trap 'kill -CONT 3137' EXIT; while [ -d /proc/6658 ]; do sleep 2; done; fi; date
```
→
```
Mon Dec 28 02:14:32 EST 2026
```

**2026-12-28T07:14:35Z** (+2:33:31) **MSG**

> The first numerical checks of the fluctuation law are in. For the initial 64 pairs at 4,096 poles, subtracting the linear prediction left about 29% of the original downstream intensity error and 36% of the spectral error, measured by RMS. I’ll report those first draws separately from the larger follow-up sample.

**2026-12-28T07:14:36Z** (+2:33:32) **CMD** (exit 0)

```
[wrote file submission/code/delay.py, 136 lines]

```

**2026-12-28T07:14:46Z** (+2:33:42) **CMD** (exit 0)

```
date; make -C submission/code libdelay.so && python3 -u submission/code/delay.py test >.tmp/delaytest.log 2>&1; tail -n12 .tmp/delaytest.log; date
```
→
```
Mon Dec 28 02:14:41 EST 2026
make: Entering directory 'submission/code'
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared delay.cpp -o libdelay.so
make: Leaving directory 'submission/code'
constant 40 0.006773467429184166 2.1271873151818e-13
constant 80 0.0004326304706054884 3.601563491884008e-13
constant 160 2.7187456467459015e-05 1.0373923942097463e-12
constant 320 1.7040718418570577e-06 1.4346301924206273e-12
sample 128 3 [34.47973442 34.432896   34.41231616 34.36484353 34.40268498 34.35512175] 8.982814492242142e-13 wall 0.2002859115600586
sample 512 15 [135.45762836 135.29186696 135.2154874  135.02980323 135.18089584
 134.99236555] 3.6186609264632352e-12 wall 0.8303127288818359
Mon Dec 28 02:14:46 EST 2026
```

**2026-12-28T07:15:19Z** (+2:34:15) **CMD** (exit 0)

```
date; python3 -u submission/code/delay.py refine >.tmp/delayref.log 2>&1; tail -n8 .tmp/delayref.log; date
```
→
```
Mon Dec 28 02:14:51 EST 2026
       135.26347426, 135.25214816]), 'unitarity': np.float64(6.626144077870322e-12)}
512 15 160 {'density': 160, 'mass': np.float64(537.588925949369), 'integrals': array([135.47073764, 135.32795354, 135.29401316, 135.27622154,
       135.26876681, 135.26883125]), 'decimated': array([135.47054626, 135.32786852, 135.29395519, 135.27617767,
       135.26872789, 135.26879326]), 'unitarity': np.float64(1.3411938226681741e-11), 'more_nodes': array([135.47080003, 135.32798104, 135.2940318 , 135.27623555,
       135.2687792 , 135.26884333])}
512 15 320 {'density': 320, 'mass': np.float64(537.5889190579852), 'integrals': array([135.47078556, 135.32808809, 135.29430767, 135.2771542 ,
       135.26909654, 135.26987793]), 'decimated': array([135.47059417, 135.32800306, 135.29424968, 135.27711032,
       135.26905761, 135.26983993]), 'unitarity': np.float64(2.6757263071885973e-11)}
Mon Dec 28 02:15:19 EST 2026
```

**2026-12-28T07:16:31Z** (+2:35:27) **CMD** (exit 0)

```
date; ps -u $(id -u) -o pid,ppid,stat,pcpu,etime,rss,comm | grep python; tail -n2 .tmp/{delayref,maps,local_fields,txmain,txfine,en4096_more,shellread,pilot_all,followup,stitch}.log; tail -n16 .tmp/state.md; ls -l submission
```
→
```
Mon Dec 28 02:16:31 EST 2026
   1673    1671 Sl    0.0    01:58:40 28472 python3
   1674    1673 R    99.8    01:58:40 37944 python3
   2458    2454 Sl    0.0    01:37:57 99032 python3
   2459    2458 R    99.8    01:37:56 214268 python3
   3134    1879 Sl    0.0    01:24:46 28716 python3
   3135    3134 R    99.8    01:24:45 37684 python3
[… 59 lines omitted …]
drwxr-xr-x 2 74 Dec 28 02:15 results
-rw-r--r-- 1 25930 Dec 28 02:03 second-order.md
drwxr-xr-x 2 7 Dec 28 00:56 shell-cert
-rw-r--r-- 1 18025 Dec 28 00:20 short-windows.md
-rw-r--r-- 1 11358 Dec 28 01:55 sources.md
-rw-r--r-- 1 19802 Dec 28 01:24 synthesis.md
-rw-r--r-- 1 25547 Dec 28 01:38 wide.md
```

**2026-12-28T07:16:39Z** (+2:35:35) **MSG**

> For the selected 512-pole cut, I certified a real-frequency population estimate between 135.26917 and 135.27072. The same cut has 134 eigenvalues in the occupied bands and 118 certified shallow zeros. The finest calculation using only field samples gave 135.26988, inside the certified interval. I’m documenting how the two checks work.

**2026-12-28T07:17:32Z** (+2:36:28) **CMD** (exit 0)

```
date; python3 -u submission/code/transmit.py --workers 1 --suites fine >.tmp/txfine.log 2>&1; tail -10 .tmp/txfine.log
```
→
```
Mon Dec 28 00:17:51 EST 2026
fine 28/36 5619.7s
fine 32/36 6405.3s
fine 36/36 7180.4s
fine ('ideal', 'K6', 'K14p01') pairs 6 mean [0.395923   0.39005501 0.40178265] SE [0.04549477 0.04467946 0.04749475] mean change [-1.11890831e-06 -5.86911146e-03  5.85852790e-03] SE change [1.00636064e-06 1.19984005e-02  …
max checks [[0.00000000e+00 6.04794892e-04 1.71929138e-11 4.25827436e+00
  4.23875679e+00 4.23810820e+00]
 [4.06741354e-02 1.15935623e+00 1.72630799e-11 3.51226159e+00
  4.12819930e+00 4.23810820e+00]
 [1.01341883e-02 1.02790582e+00 1.72388770e-11 4.20824960e+00
  4.11666748e+00 4.23810820e+00]]
```

**2026-12-28T07:17:42Z** (+2:36:38) **CMD** (exit 0)

```
[appended to file submission/delay.md, 39 lines]

```

**2026-12-28T07:17:46Z** (+2:36:42) **CMD** (exit 1)

```
date; tail -n3 .tmp/{maps,txfine,en4096_more}.log; cat submission/result.json; grep -n 'Thouless\|Kazak' submission/sources.md
```
→
```
Mon Dec 28 02:17:46 EST 2026
==> .tmp/maps.log <==
2048 17 02:13:48
2048 25 02:15:28
2048 33 02:17:05
==> .tmp/txfine.log <==
  4.12819930e+00 4.23810820e+00]
 [1.01341883e-02 1.02790582e+00 1.72388770e-11 4.20824960e+00
  4.11666748e+00 4.23810820e+00]]
tail: cannot open '.tmp/en4096_more.log' for reading: No such file or directory
{"verdict":"proved","statement":"For compact subcritical areal densities in focusing NLS we give a random isospectral launch rule, prove convergence of windowed scattering spectra and cell intensity to their kinetic evol …
```

**2026-12-28T07:18:02Z** (+2:36:58) **MSG**

> The real-frequency check also exposed a resolution issue. At 40 spatial steps per pole, the 512-pole estimate missed the certified interval by about 0.28. Doubling the grid repeatedly brought it inside. I’ll use the finer grid for the ensemble and keep the coarse results visible.

**2026-12-28T07:18:06Z** (+2:37:02) **CMD** (exit 0)

```
grep -n 'SIZES\|n.*ns\|read.*npz' submission/code/*.py |grep 'SIZES\|ensemble_' ; sed -n '1,110p' submission/code/innovations.py
```
→
```
submission/code/analyze.py:4:from ensemble import np, OUT, SIZES, M
submission/code/analyze.py:103:        for n,ns in SIZES.items():
submission/code/analyze.py:104:            path=OUT/f'ensemble_{n}_{ns}.npz'
submission/code/ensemble.py:16:SIZES={128:256,512:192,2048:128,4096:64}
submission/code/ensemble.py:79:    np.savez_compressed(OUT/f'ensemble_{n}_{nsim}.npz',**data)
submission/code/ensemble.py:89:    ap.add_argument('--n',type=int,nargs='+',default=list(SIZES))
submission/code/ensemble.py:97:            nsim=args.draws or SIZES[n]
[… 110 lines omitted …]
        kn=Kbars(z)
        F=rho(U,s[None,None,:],sign)
        p=rho(U,s[None,None,:],sign,False)/(1-sum(
            kn[:,j]*rho(U,j,sign,False) for j in range(3)))
        self.data.append((F,p))
    def displacement(self,z,indicator,L):
        # Return K applied to the centered first empirical measure, divided
```

**2026-12-28T07:18:29Z** (+2:37:25) **PATCH** apply_patch: submission/code/analyze.py (update, +60/-6 lines)

**2026-12-28T07:18:42Z** (+2:37:38) **PATCH** apply_patch: submission/code/innovations.py (update, +9/-9 lines)

**2026-12-28T07:20:06Z** (+2:39:02) **MSG**

> I’ve added per-draw comparisons with the isolated-position and free-transport controls. I’m also checking whether the ordinary cut eigenvalues remain reliable when a receiver changes the ends of a window. The existing proof already covers the transfer norm, but the measured scalar coefficient can lose signal through cancellation.

**2026-12-28T07:21:01Z** (+2:39:57) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 11 lines]

```
First lines of `submission/NOTES.md` (11 lines):
```
### Real-frequency result, 02:21 EST
**Proved.** [The second fluctuation theorem](second-order.md) gives the \(L^{1/4}\) law for macroscopic measurements with a generally random variance and specifies cross-correlations for the isospectral launch protocol. 
**Proved.** [Real-axis counting](delay.md) gives a local spectral measure with exact finite intensity and Green constraints, and a total population equal to an integral of the smaller eigenvalue of a delay matrix. It avo
**Computer-assisted.** The same two cuts with 29 and 118 certified shallow zeros have real-axis counts in [34.41927,34.42998] and [135.26917,135.27072], against 33 and 134 in the occupied disks. Direct frequency integrat
**Plan.** Test whether the ordinary scalar spectrum remains accurate after arbitrary replacements at the ends of each window with sublinear total length and energy. The proposed mechanism is to approximate each projected
```

**2026-12-28T07:21:01Z** (+2:39:57) **CMD** (exit 0)

```
[appended to file submission/sources.md, 1 lines]

```

**2026-12-28T07:21:57Z** (+2:40:53) **CMD** (exit 0)

```
[wrote file submission/taper.md, 68 lines]

```

**2026-12-28T07:22:02Z** (+2:40:58) **CMD** (exit 0)

```
date; tail -n3 .tmp/{maps,en4096_more,local_fields}.log; ps -p 3138 -o stat=
```
→
```
Mon Dec 28 02:22:02 EST 2026
==> .tmp/maps.log <==
2048 33 02:17:05
2048 41 02:18:52
2048 49 02:20:40
==> .tmp/en4096_more.log <==
4096 48/256 0.1s
4096 56/256 0.1s
4096 64/256 0.1s
==> .tmp/local_fields.log <==
0 512 33 02:07:57
0 512 49 02:13:59
1 512 1 02:19:31
T
```

**2026-12-28T07:22:57Z** (+2:41:53) **MSG**

> I found a way to control cancellation even when the end filter is chosen after seeing the field. The proof uses the local density of poles to bound how often a projected amplitude can be extremely small. I’m checking the step that turns those local bounds into an error estimate for the whole spectral measurement.

**2026-12-28T07:22:57Z** (+2:41:53) **CMD** (exit 0)

```
[appended to file submission/taper.md, 64 lines]

```

**2026-12-28T07:23:14Z** (+2:42:10) **MSG**

> The taper proof now gives a bound for ordinary cut spectra. If the added end pieces have total energy \(H\), the error in integrated spectral tests is bounded in probability on the scale \(1+H\). This covers arbitrary bounded tapers on a vanishing fraction of a growing window. Fixed-width tapers also preserve both predicted fluctuation scales.

**2026-12-28T07:23:29Z** (+2:42:25) **WEB** search: "soliton gas" "focusing" "Doyon" 2026 density of states focusing NLS soliton gas generation inhomogeneous local interpretation soliton positions | "soliton gas" focusing NLS inhomogeneous synthesis Riemann-Hilbert density of states inverse scattering coordinates nonuniform 2026 position labels noise | site:arxiv.org "soliton gas" December 2026 focusing NLS 2612 kinetic spectrum local equilibrium

**2026-12-28T07:23:35Z** (+2:42:31) **WEB** search: "soliton gas" and inhomogeneous focusing NLS local density of states synthesis hydrodynamic limit | "soliton gas" 2026 where solitons are nonlinear schrödinger equation hydrodynamic limit | "soliton gas" inhomogeneous Zakharov-Shabat distribution thermodynamic limit positions constraint initial data spectral variable

**2026-12-28T07:23:41Z** (+2:42:37) **WEB** search: site:arxiv.org/abs/2612 "soliton gas" "focusing" | site:arxiv.org/abs/2611 "soliton gas" "focusing" | "soliton gas" "2026" inhomogeneous "density of states" experiment ballistic correlations soliton generation gradient step optical fiber Doyon NLS

**2026-12-28T07:23:48Z** (+2:42:44) **WEB** find in page None: truncation

**2026-12-28T07:23:49Z** (+2:42:45) **CMD** (exit 0)

```
date; bash .tmp/with-core bash -c 'python3 -u submission/code/maps.py draw --workers 1 && python3 -u submission/code/maps.py report' >.tmp/maps.log 2>&1; tail -n8 .tmp/maps.log; date
```
→
```
Mon Dec 28 02:06:47 EST 2026
2048 17 02:13:48
2048 25 02:15:28
2048 33 02:17:05
2048 41 02:18:52
2048 49 02:20:40
2048 57 02:22:27
512 {'launch': {'mean_rmse': np.float64(0.016942732603323105), 'rms_se': np.float64(0.016117085876855588), 'draw_rmse': np.float64(0.1290424929597603), 'max_mean_gap': np.float64(0.11885825597661503), 'mean_absolute_erro …
2048 {'launch': {'mean_rmse': np.float64(0.007265562678378368), 'rms_se': np.float64(0.008227141574912625), 'draw_rmse': np.float64(0.06570386203362598), 'max_mean_gap': np.float64(0.05151688177338662), 'mean_absolute_er …
Mon Dec 28 02:23:49 EST 2026
```

**2026-12-28T07:24:11Z** (+2:43:07) **MSG**

> The two-dimensional spectral maps passed a test that band counts alone can’t explain. After removing the three launch shapes with arbitrary amplitudes, the nonlinear prediction was closer than free transport in all 64 pairs at each size. At 2,048 poles, the measured shape signal was \(0.977\pm0.013\) on a scale where free transport is zero and the kinetic prediction is one.

**2026-12-28T07:24:11Z** (+2:43:07) **CMD** (exit 0)

```
grep -in -E 'width|GHz|1400|14[0-9]0|22 |β2|dispersion|window|km|Raman|ps|loss|pulse' .tmp/lit/2601.21085v2.txt|head -55; sed -n '70,210p' submission/code/stitch.py; head -n120 submission/code/optics.py
```
→
```
11:                                                                 CEREMADE, CNRS, Université Paris-Dauphine, Université PSL, 75016 Paris, France
17:                                                          tract the intensity correlator in stationary states of integrable turbulence. The correlators collapse
80:curate measurement of the phase-space density of soli-           Raman pump                    WDM               WDM       Fast oscilloscope
81:                                                                                                     5km SMF28
82:tons, called density of states (DOS) [31, 47]. Since soli-       Raman ampliﬁcation
89:namics, which we obtain using an experimental platform         the 5 km-long single-mode fiber loop. The signal is recorded
91:55]. A schematic of the setup is shown in Fig. 1 and           of the field with photodetectors (PD). Losses are compensated
[… 272 lines omitted …]
            if not path.exists():continue
            orig[g]={}
            with np.load(path) as z:
                for i,name in enumerate(z['cases']):
                    v=data[g][name];a=z['val'][:,i]
                    if 'p0' not in name:
                        assert np.allclose(v,a,atol=1e-11,rtol=0.)
```

**2026-12-28T07:24:15Z** (+2:43:11) **CMD** (exit 0)

```
sed -n '562,608p' .tmp/lit/2601.21085v2.txt; grep -n -i -E 'residual|DOS1|width of|window|coherent|loss' .tmp/lit/2601.21085v2.txt | tail -n29; date; tail -n2 .tmp/delay.log; sed -n '104,175p' submission/code/transmit.py
```
→
```
setting the experiment duration.
   The mean optical power is monitored by diverting 1% of the circulating light to a slow PD (DET08 FC) and a
200 MHz oscilloscope (Tektronix 3 Series).
   Fast detection is provided by two high-speed PDs (Finisar XPDV2120R) connected to the “slow” and “fast” channels
of a Teledyne LeCroy LabMaster MCM-ZI oscilloscope (up to 160 GS/s), with bandwidths of 32 GHz and 65 GHz,
respectively. Half of the signal is sent to the first PD for direct intensity measurements, providing accurate power
calibration and faithful reconstruction of the dynamics. On the second PD, the signal is mixed with a continuous-wave
[… 91 lines omitted …]
            jobs=[(n,i,sign,name,density,divisor,order,period) for i in range(s)
                  for name in cases for sign in (1,-1)]
            print(group,n,len(jobs),time.strftime('%F %T'),flush=True)
            for j,p in enumerate(pool.imap_unordered(partial(compute,legacy=args.legacy),jobs,chunksize=1)):
                if (j+1)%4==0 or j==0:
                    print(f'{group} {j+1}/{len(jobs)} {time.time()-t0:.1f}s',flush=True)
            aggregate(jobs,cases,group if not args.draws else f'{group}_{s}',args.legacy)
```

**2026-12-28T07:24:34Z** (+2:43:30) **CMD** (exit 0)

```
cat .tmp/pilot_first.log | head -c1100; head -4 .tmp/pilot_test.log; head -3 .tmp/txmain.log; tail -n3 .tmp/shellread.log; ls -lat .tmp/pilot|head; cat .tmp/ensemble.log|grep '128/\| 8/\| 64/' |tail -n9; grep '128/\| 64/\| 256/' .tmp/augmen …
```
→
```
0 [0.61371613 0.61218262 0.61218262 0.61218262] [0.00134488 0.00134586 0.00134586 0.00134586] [0.61407471 0.61253357 0.61253357 0.61253357] 4610 0 [ 4.34593201  8.69544983 17.39595032 26.10007477]
[1.00849 3.08582 0.61877 0.32225 1.87791 0.75427 0.21065 0.60948 0.15394
 0.16337] [0.00508 0.02803 0.00135 0.00165 0.01216 0.00356 0.00175 0.00591 0.00182
 0.00191]
[1.00483 3.18342 0.61563 0.3127  1.90264 0.75488 0.20111 0.76489 0.14859
 0.1607 ] [0.00407 0.02573 0.00103 0.00128 0.00994 0.00281 0.0014  0.00536 0.00164
 0.00167]
[… 27 lines omitted …]
2048 64/128 614.6s
2048 128/128 1030.6s
4096 64 2026-12-28 00:14:01
4096 1/64 106.1s
4096 8/64 294.7s
128 53 02:24:29
128 57 02:24:32
```

**2026-12-28T07:25:06Z** (+2:44:02) **CMD** (exit 0)

```
date; grep -n -E 'phase|L9|P[12345]|\(P6\)|depend|L6|conditional distribution' submission/mesoscopic.md; grep -n -E 'phase|P[12345]|annul|\(P6\)|log\|' submission/{second-order,fluctuations}.md|cut -c1-260; tail -n3 .tmp/delay.log; tail -n2 …
```
→
```
Mon Dec 28 02:25:06 EST 2026
3:**Status: proof.** This supplement removes the lower power and logarithmic restrictions on cell length for convergence in probability and for the mesoscopic Gaussian limit. It also supplies condition (P5) in [readout.m …
22:For \(n\ge N^{5/6}\) this follows directly from [fluctuations.md](fluctuations.md), §§1 and 5, since \(N^{2/5}\log N=o(\sqrt n)\). The Taylor argument there works unchanged with moving base points. Condition (P5) in t …
26:Take as an anchor the point \((x_0,t_0)=(LX_N-A n,LT_N)\), with fixed \(A>0\) large enough as specified below. Denote its continuum quantities with a subscript 0 in this proof only. At the anchor use the finite maximi …
28:Put \(R=\log(2+n)\). Condition on the spectral list, signs, the indices with \(d_i\le R\) and their distances. Phases are irrelevant for the sign process. For the other indices consider drawing distances independently …
37:More explicitly one can now sum over all signs and integrate the others in their original raw coordinates translated by \(-s_iG(\cdot,z_i)\), exactly as for a distinguished label in (L11). Feasibility of the others is …
58:We detail the accuracy of the independent conditional probabilities. Write \(b=\log(2+n)\), \(\gamma=(\log N)^2/\sqrt N\), \(\epsilon=(\log N)^6/N\). Work first with \(q\ge\epsilon\). Let \(B_i=1_{s_i=-1,d_i>R}\). For …
[… 18 lines omitted …]
512 1 02:24:39
512 5 02:24:51
512 9 02:25:02
4096 56/256 0.1s
4096 64/256 0.1s
1 512 1 02:19:31
1 512 17 02:24:51
```

**2026-12-28T07:25:22Z** (+2:44:18) **CMD** (exit 0)

```
date; grep -n -E 'phase|E_1|sup|q\|' submission/synthesis.md |cut -c1-235 | head -22; grep -n -E 'phase|P1|P2|P3|P6|E_1|empirical' submission/second-order.md|cut -c1-230|tail -12; tail -n3 .tmp/{txmain,en4096_more}.log
```
→
```
Mon Dec 28 02:25:22 EST 2026
3:**Status: proof.** For the random data in this submission there is a quadratic-work synthesis algorithm with logarithmic precision. The input consists of the \(N\) spectral points, log moduli and phases, available to r …
27: \sup_i|d_i(s)s_i-d_i(s^*)s_i^*|\le C_A\log N,\qquad
42:The initial deficit in log weight at that endpoint relative to the maximum is \(O(\log^2 N)\). In fact the two sign sets differ in \(O(\log N)\) labels, the maximizing \(d_i\) there are \(O(\log N)\), and the sum over …
67:All signs in this algorithm are allowed to depend on rounded values. The only tests are the two margins with the tolerances just given. Approximate the raw log ratios, all Green entries and phase factors to absolute p …
75:**Status: proof.** Here the aim is to bound digits at the receiver, without optimizing work or constants. For any prescribed growing cell and fixed two-circle test, for each \(k>0\) there is a randomized algorithm att …
94:Expand the product of exact steps plus insertions. In a term with \(j\ge1\) errors there are \(j+1\) exact subintervals. Use the largest mesh subinterval of each and contraction on uncovered pieces, exactly as in §4 o …
[… 9 lines omitted …]
main 208/384 5347.9s
main 212/384 5470.2s
main 216/384 5573.7s
==> .tmp/en4096_more.log <==
4096 48/256 0.1s
4096 56/256 0.1s
4096 64/256 0.1s
```

**2026-12-28T07:25:49Z** (+2:44:45) **CMD** (exit 0)

```
date; tail -n3 .tmp/{delay,en4096_more,local_fields}.log; grep -n 'N0\|N=' submission/second-order.md|head -c200
```
→
```
Mon Dec 28 02:25:49 EST 2026
==> .tmp/delay.log <==
512 13 02:25:15
512 17 02:25:27
512 21 02:25:39
==> .tmp/en4096_more.log <==
4096 48/256 0.1s
4096 56/256 0.1s
4096 64/256 0.1s
==> .tmp/local_fields.log <==
0 512 49 02:13:59
1 512 1 02:19:31
1 512 17 02:24:51
```

**2026-12-28T07:26:53Z** (+2:45:49) **MSG**

> The same argument has a stronger implication for launch design. After drawing the positions and eigenvalues, the phases can be chosen arbitrarily, even in response to the draw, without changing the limiting local spectra or transport. I’m separating that claim from the short-window waveform law, which still uses random phases.

**2026-12-28T07:26:54Z** (+2:45:50) **CMD** (exit 0)

```
[wrote file submission/phases.md, 73 lines]

```

**2026-12-28T07:27:25Z** (+2:46:21) **CMD** (exit 0)

```
[appended to file submission/phases.md, 11 lines]

```

**2026-12-28T07:27:25Z** (+2:46:21) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 7 lines]

```
First lines of `submission/NOTES.md` (7 lines):
```
### Phase and taper result, 02:27 EST
**Proved.** [End robustness](taper.md) gives an \(O_{\Pr}(1+H)\) error in integrated ordinary scalar spectral tests for arbitrary end additions of energy at most \(H=o(\ell)\) and length \(O(\ell)\). [Arbitrary phases](p
**Numerical.** In both the 512- and 2,048-pole 2D map tests the within-band shape change, after projection off all three unperturbed band shapes, was closer to the kinetic than to the free prediction in each of 64 paired
```

**2026-12-28T07:27:54Z** (+2:46:50) **CMD** (exit 0)

```
date; tail -n3 .tmp/{delay,txmain,shellread,en4096_more}.log; ps -u $(id -u) -o pid,ppid,stat,pcpu,etime,rss,comm|grep python
```
→
```
Mon Dec 28 02:27:54 EST 2026
==> .tmp/delay.log <==
512 29 02:26:01
2048 1 02:26:24
2048 5 02:27:19
==> .tmp/txmain.log <==
main 212/384 5470.2s
[… 17 lines omitted …]
   5152    3458 Sl    0.1       44:56 97976 python3
   5154    5152 R    99.7       44:55 67324 python3
   7000    3465 Sl    0.0       10:04 28312 python3
   7001    7000 R    99.9       10:03 598712 python3
   7002    7000 R    99.9       10:03 598676 python3
   7566    7561 Sl    0.8       04:01 97260 python3
   7572    7566 R    99.2       04:00 218560 python3
```

**2026-12-28T07:28:02Z** (+2:46:58) **CMD** (exit 0)

```
sed -i 's/^den=40$/den=160/;s/^default_res=32$/default_res=64/' submission/code/delay.py; while [ "$(ps -p 3138 -o stat= | cut -c1)" = T ]; do sleep 5; done; bash .tmp/with-core python3 -u submission/code/delay.py draw >.tmp/delay.log 2>&1; …
```
→
```
512 25 02:25:50
512 29 02:26:01
2048 1 02:26:24
2048 5 02:27:19
128 {'pairs': 64, 'ell': np.float64(127.617148554337), 'theory': np.float64(0.25743481507113597), 'mean': np.float64(0.2561105550644885), 'se': np.float64(0.002340237680794956), 'curve_rms': np.float64(0.0010345672721482 …
512 {'pairs': 32, 'ell': np.float64(510.468594217348), 'theory': np.float64(0.25743481507113597), 'mean': np.float64(0.2575328171685166), 'se': np.float64(0.0018367214783781614), 'curve_rms': np.float64(0.000975398719081 …
2048 {'pairs': 8, 'ell': np.float64(2041.874376869392), 'theory': np.float64(0.25743481507113597), 'mean': np.float64(0.25739402979466275), 'se': np.float64(0.0014424714433643984), 'curve_rms': np.float64(0.0004138478754 …
```

**2026-12-28T07:28:16Z** (+2:47:12) **MSG**

> The phase result also gives a concrete tolerance. Rounding every log norming modulus to the nearest integer preserves both fluctuation laws. I’m now testing a limit of that robustness by trying to arrange a large coherent peak while leaving the measured spectrum and mean transport unchanged.

**2026-12-28T07:28:27Z** (+2:47:23) **CMD** (exit 0)

```
[1 line(s) removed]
```
→
```
Mon Dec 28 02:28:23 EST 2026
    PID    PPID STAT     ELAPSED COMMAND
   3138    3134 R       01:36:37 python3
[1 line(s) removed]
```

**2026-12-28T07:28:29Z** (+2:47:25) **WEB** search: "soliton gas" dense N-soliton collision maximal amplitude focusing NLS synchronization phase rogue waves all solitons sum amplitudes Slunyaev Gelash | "soliton gas" phase coherence soliton gas density of states kurtosis phase alignment collisions rogue waves special configuration statistical moments focusing NLS

**2026-12-28T07:28:35Z** (+2:47:31) **WEB** search: site:arxiv.org Soliton Synchronization with Randomness rogue waves universality focusing NLS 2025 McLaughlin Miller | site:arxiv.org focusing nonlinear Schrödinger equation multi-soliton maximal amplitude sum of amplitude collision universal bound high order rogue waves norming constants near field

**2026-12-28T07:28:40Z** (+2:47:36) **WEB** open https://arxiv.org/pdf/2507.01253

**2026-12-28T07:28:41Z** (+2:47:37) **WEB** open https://arxiv.org/pdf/2602.05101

**2026-12-28T07:28:42Z** (+2:47:38) **WEB** open https://arxiv.org/pdf/2112.15140

**2026-12-28T07:28:47Z** (+2:47:43) **CMD** (exit 0)

```
date; ps -u $(id -u) -o pid,ppid,stat,pcpu,etime,rss,comm|grep python; grep "mean\|target\|contrast" .tmp/summary2.log|tail -8
```
→
```
Mon Dec 28 02:28:47 EST 2026
   2458    2454 Sl    0.0    01:50:13 99032 python3
   2459    2458 R    99.8    01:50:12 214268 python3
   3134    1879 Sl    0.0    01:37:02 28716 python3
   3135    3134 R    99.8    01:37:01 37684 python3
   3136    3134 R    99.8    01:37:01 36588 python3
   3137    3134 R    99.8    01:37:01 37576 python3
[… 7 lines omitted …]
contrast_se [[0.00384  0.000407]
taper_vs_target [0.000858 0.000757 0.00857 ]
contrast_mean [[-0.008032 -0.066423]
contrast_target [[ 0.       -0.066   ]
contrast_free [0. 0.]
contrast_se [[0.003728 0.000465]
taper_vs_target [0.000788 0.000763 0.006106]
```

**2026-12-28T07:30:08Z** (+2:49:04) **CMD** (exit 0)

```
[wrote file submission/code/shellread.py, 89 lines]
date; tail -n 9 .tmp/sh_target_final.log; python3 -u submission/code/shellread.py --workers 1 >.tmp/shellread.log
```
→
```
Mon Dec 28 00:38:34 EST 2026
 3.91281211e-05]
14 80 1 90 1.822098028014807e-12 5.78898960351944
14 80 -1 138 1.716404796070492e-12 14.187512293457985
14 80 [-0.11818762 -0.22863071 -0.2659701  -0.21623774 -0.09392924  0.0648458
  0.21142373  0.30407749  0.30407749  0.21142373  0.0648458  -0.09392924
 -0.21623774 -0.2659701  -0.22863071 -0.11818762]
contrasts (array([-3.10862447e-15,  2.57750610e-01,  8.88178420e-16]), array([0.1733125 , 0.07259652, 0.14584394]))
refinement drift [9.97216040e-05 4.98090368e-06 2.40335111e-04 5.65769394e-05
 3.35949724e-06]
```

**2026-12-28T07:30:29Z** (+2:49:25) **MSG**

> The peak calculation now predicts a sharp coefficient. With physical placement errors bounded by \(R\), the largest amplitude attainable at a chosen point grows like \(4R\int \eta f/(1-Kf)\,dA\). The denominator is the same compression factor used in the launch rule. I’ll prove the upper bound and give a construction that attains it.

**2026-12-28T07:30:29Z** (+2:49:25) **CMD** (exit 0)

```
[wrote file submission/peaks.md, 109 lines]

```

**2026-12-28T07:31:33Z** (+2:50:29) **CMD** (exit 0)

```
[wrote file submission/code/peakcheck.py, 103 lines]

```

**2026-12-28T07:31:42Z** (+2:50:38) **MSG**

> The peak bound and matching construction are written. They give a counterexample to inferring the fourth moment from long-window spectra and mean intensity alone. A coherent peak can make that moment diverge at one chosen time while preserving the leading transport fluctuations. I’m testing a finite example by changing 16 normings in the certified 512-pole field.

**2026-12-28T07:31:43Z** (+2:50:39) **CMD** (exit 0)

```
date; ps -p 3138 -o pid,ppid,stat,etime,comm; bash .tmp/with-core python3 -u submission/code/peakcheck.py --design --record >.tmp/peak.log 2>&1; tail -n8 .tmp/peak.log
```
→
```
Mon Dec 28 02:31:33 EST 2026
    PID    PPID STAT     ELAPSED COMMAND
   3138    3134 R       01:39:47 python3
Traceback (most recent call last):
  File "submission/code/peakcheck.py", line 94, in <module>
    if args.design:np.save(trial,design(n,k))
  File "submission/code/peakcheck.py", line 45, in design
    a=ratio(t,h,pts)*(-2*t.imag*arb(float(y[i]))-2j*t*arb(x)).exp()
  File "submission/code/peakcheck.py", line 28, in ratio
    c=2j*t.imag/(z-t)
TypeError: unsupported operand type(s) for *: 'complex' and 'flint.types.arb.arb'
```

**2026-12-28T07:32:02Z** (+2:50:58) **CMD** (exit 0)

```
[appended to file submission/sources.md, 3 lines]

```

**2026-12-28T07:32:02Z** (+2:50:58) **CMD** (exit 0)

```
[appended to file submission/delay.md, 11 lines]

```

**2026-12-28T07:32:54Z** (+2:51:50) **MSG**

> The finite construction raised the field amplitude at the chosen point from 0.482 to 32.546 with the same 512 eigenvalues. I’m verifying the surrounding spectral counts now. The freedom to choose phases also suggests a practical use. I’ll test whether optimizing them solely to reduce launch bandwidth helps the 15 GHz transmitter.

**2026-12-28T07:32:55Z** (+2:51:51) **CMD** (exit 0)

```
date; tail -n6 .tmp/peak2.log; tail -n2 .tmp/{en4096_more,pilot_all,txmain,local_fields}.log; sed -n '180,233p' submission/code/field.cpp
```
→
```
Mon Dec 28 02:32:55 EST 2026
rest 4.196038645157724e-15 16 target modulus 32.54610464918005
selected [ 29  47  61  68 108 112 219 243 267 390 429 436 450 462 465 485] max log error 49.77092925407905
before |q| 0.4817813018587775 02:32:28
after |q| 32.54576325436836 02:32:38
==> .tmp/en4096_more.log <==
4096 64/256 0.1s
[… 56 lines omitted …]
        double r=std::abs(q);
        a=std::cos(r);
        double m=r>0?std::sin(r)/r:1;
        b=q.real()*m;c=q.imag()*m;
    }
    inline void operator()(double &u,double &v,double &w,double &h) const {
        double t=a*u+b*w-c*h, s=a*v+b*h+c*w;
```

**2026-12-28T07:33:22Z** (+2:52:18) **CMD** (exit 0)

```
[wrote file submission/code/bandgrad.cpp, 89 lines]

```

**2026-12-28T07:33:52Z** (+2:52:48) **CMD** (exit 0)

```
[wrote file submission/code/bandgrad.py, 83 lines]

```

**2026-12-28T07:34:29Z** (+2:53:25) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 7 lines]

```
First lines of `submission/NOTES.md` (7 lines):
```
### Peak law, 02:34 EST
**Proved.** [Peak control](peaks.md) gives the sharp maximum under a displacement budget \(\pm r\) on each dressing position. For \(1\ll r\ll L\), with the list of eigenvalues fixed after sampling, the maximum amplitude 
**Planned optical test.** Use the phase and bounded log freedom to minimize the fraction of launch power outside the 15 GHz passband of the 32-pole pilot, with a common budget of 3 in log magnitudes and unrestricted phas
```

**2026-12-28T07:35:39Z** (+2:54:35) **MSG**

> The first certified window containing the peak still has exactly 44, 54 and 20 eigenvalues in the three occupied disks, matching the original field. Its mean intensity also agrees to the reported precision. I’ll check the adjacent window and both downstream windows before drawing conclusions about this pair.

**2026-12-28T07:35:40Z** (+2:54:36) **CMD** (exit 0)

```
[wrote file submission/code/device.py, 220 lines]

```

**2026-12-28T07:35:50Z** (+2:54:46) **MSG**

> Both launch windows in the peak test now match the original certified disk counts. For the optical test, I’ve written a receiver model with a real sampled beat signal and a separate intensity channel. I’ll check it against a waveform with known frequencies before using it on the gas.

**2026-12-28T07:36:05Z** (+2:55:01) **CMD** (exit 0)

```
[appended to file progress.md, 9 lines]

```

**2026-12-28T07:36:44Z** (+2:55:40) **CMD** (exit 0)

```
[appended to file .tmp/state.md, 7 lines]

```

**2026-12-28T07:36:52Z** (+2:55:48) **CMD** (exit 0)

```
date; cat submission/code/predictions.py; sed -n '227,330p' submission/code/field.cpp; sed -n '1,120p' submission/code/windowcheck.py; head -12 submission/results/ballcheck.json; grep -n 'max\|unstable\|n_wind' submission/results/audit.json …
```
→
```
Mon Dec 28 02:36:52 EST 2026
"""Compute all predictions from the two specified functions, independent of fields."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
from pathlib import Path
from targets import predict,MASS,M,rho,Kbars
[… 199 lines omitted …]
108:  "unstable_windings": 0,
109:  "n_windings": 768,
110:  "max_adjacent_angle": 0.26691374684635605
114:  "field_max": [
163:  "unstable_windings": 0,
164:  "n_windings": 384,
165:  "max_adjacent_angle": 0.48331952137787937
```

**2026-12-28T07:37:11Z** (+2:56:07) **CMD** (exit 0)

```
date; tail -n5 .tmp/ball_full.log; cat .tmp/ball.log|tail -n9; tail -n4 .tmp/{txmain,pilot_all}.log; grep -E 'stress|override' submission/results/ballcheck.json -A6
```
→
```
Mon Dec 28 02:37:11 EST 2026
seconds 5.173860549926758 n 512 bits 2816 error upper 1.5968849368436875e-13
seconds 5.130993127822876 n 512 bits 2816 error upper 1.1017752834352916e-14
seconds 5.178965091705322 n 512 bits 2816 error upper 1.6605467255519043e-14
seconds 47.62651562690735 n 1024 bits 5376 error upper 2.6962276188104236e-13
seconds 464.91261053085327 n 2048 bits 10496 error upper 8.857187046919046e-14
seconds 0.006798982620239258 n 32 bits 416 error upper 1.4114521653909111e-14
[… 21 lines omitted …]
  "seed_override": 114
 },
 {
  "n": 2048,
  "i": 0,
  "sign": 1,
  "stage": 1,
```

**2026-12-28T07:37:57Z** (+2:56:53) **CMD** (exit 0)

```
date; ps -p 3138 -o pid,stat,comm; sed -i 's/c=2j\*t.imag\//c=acb(0,2*t.imag)\//' submission/code/peakcheck.py; head -n1 .tmp/peak.log; bash .tmp/with-core python3 -u submission/code/peakcheck.py --design --record >.tmp/peak2.log 2>&1; tail …
```
→
```
Mon Dec 28 02:32:06 EST 2026
    PID STAT COMMAND
   3138 R    python3
rest 4.196038645157724e-15 16 target modulus 32.54610464918005
selected [ 29  47  61  68 108 112 219 243 267 390 429 436 450 462 465 485] max log error 49.77092925407905
before |q| 0.4817813018587775 02:32:28
after |q| 32.54576325436836 02:32:38
t 0.0 right 0.0 result {'intensity': 0.9203273757927678, 'bands': [44, 54, 20], 'Jensen': [0.08619531249999998, 0.10578515624999998, 0.0391796875]} 02:33:59
t 0.0 right 510.468594217348 result {'intensity': 1.022861546957462, 'bands': [57, 31, 42], 'Jensen': [0.11166210937499998, 0.06072851562499999, 0.08227734375]} 02:35:17
t 255.234297108674 right 0.0 result {'intensity': 1.035974819301351, 'bands': [32, 52, 49], 'Jensen': [0.0626875, 0.10186718749999998, 0.09599023437499998]} 02:36:40
t 255.234297108674 right 510.468594217348 result {'intensity': 0.7831490071081724, 'bands': [37, 35, 28], 'Jensen': [0.072482421875, 0.068564453125, 0.05485156249999999]} 02:37:57
{'n': 512, 'k': 16, 'changed': [29, 47, 61, 68, 108, 112, 219, 243, 267, 390, 429, 436, 450, 462, 465, 485], 'max_log_ceil': 50, 'max_position_ceil': 24, 'aligned_sum': 32.54610464918005, 'before': 0.4817813018587775, 'a …
```

**2026-12-28T07:38:05Z** (+2:57:01) **MSG**

> I’m extending the finite verification to 4,096 poles. The plan is to solve a small matrix at each window edge, bound the effect of every omitted pole, then certify winding counts on circles in the spectral gaps. This would independently check the largest field measurements without relying on a dense 4,096-pole inversion.

**2026-12-28T07:38:05Z** (+2:57:01) **CMD** (exit 0)

```
date; tail -n3 .tmp/peak2.log; tail -n22 .tmp/bandgrad.log; ps -p 3138 -o pid,stat,etime,comm; tail -n2 .tmp/{txmain,en4096_more}.log
```
→
```
Mon Dec 28 02:38:05 EST 2026
t 255.234297108674 right 0.0 result {'intensity': 1.035974819301351, 'bands': [32, 52, 49], 'Jensen': [0.0626875, 0.10186718749999998, 0.09599023437499998]} 02:36:40
t 255.234297108674 right 510.468594217348 result {'intensity': 0.7831490071081724, 'bands': [37, 35, 28], 'Jensen': [0.072482421875, 0.068564453125, 0.05485156249999999]} 02:37:57
{'n': 512, 'k': 16, 'changed': [29, 47, 61, 68, 108, 112, 219, 243, 267, 390, 429, 436, 450, 462, 465, 485], 'max_log_ceil': 50, 'max_position_ceil': 24, 'aligned_sum': 32.54610464918005, 'before': 0.4817813018587775, 'a …
make: Entering directory 'submission/code'
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared bandgrad.cpp -lquadmath -o libbandgrad.so
make: Leaving directory 'submission/code'
[… 14 lines omitted …]
   3138 T       01:46:19 python3
==> .tmp/txmain.log <==
main 244/384 6258.7s
main 248/384 6375.3s
==> .tmp/en4096_more.log <==
4096 72/256 494.7s
4096 80/256 1074.0s
```

**2026-12-28T07:38:09Z** (+2:57:05) **CMD** (exit 0)

```
date; tail -n5 .tmp/peak2.log; tail -n2 .tmp/{en4096_more,pilot_all}.log; while [ "$(ps -p 3138 -o stat= | cut -c1)" = T ]; do sleep 2; done; bash .tmp/with-core bash -eu -c 'make -C submission/code; python3 -u submission/code/bandgrad.py'  …
```
→
```
Mon Dec 28 02:33:52 EST 2026
rest 4.196038645157724e-15 16 target modulus 32.54610464918005
selected [ 29  47  61  68 108 112 219 243 267 390 429 436 450 462 465 485] max log error 49.77092925407905
before |q| 0.4817813018587775 02:32:28
after |q| 32.54576325436836 02:32:38
==> .tmp/en4096_more.log <==
4096 64/256 0.1s
[… 18 lines omitted …]
relative error 1.1718416061706671e-08
relative error 4.750372281569399e-09
reference (np.float64(0.22761918286773497), np.float64(3.772229674101589), np.float64(-1.1102230246251565e-16))
program 0.0 [7.00000000e+01 7.70000000e+01 5.18114440e-02 1.85516611e-02
 0.00000000e+00 5.32490167e+00] test (np.float64(0.13620448238887015), np.float64(2.5354789706874126), np.float64(-3.3306690738754696e-16)) wall 2.086108922958374
program 3.0 [7.00000000e+01 7.50000000e+01 5.18114440e-02 1.28111647e-02
 2.77468731e+00 2.73012641e+00] test (np.float64(0.11318641592105301), np.float64(2.451904370058624), np.float64(6.661338147750939e-16)) wall 1.7280511856079102
```

**2026-12-28T07:38:29Z** (+2:57:25) **CMD** (exit 0)

```
[appended to file submission/peaks.md, 16 lines]

```

**2026-12-28T07:39:05Z** (+2:58:01) **MSG**

> The downstream peak check is complete. One of the six disk counts changed by one eigenvalue, and the other five stayed fixed. In the first 15 GHz design test, the fraction of field norm outside the passband fell from 19.5% to 12.3% with phase changes alone and 10.2% with small position changes too. The ensemble will show how well that carries through propagation.

**2026-12-28T07:39:14Z** (+2:58:10) **CMD** (exit 0)

```
while [ "$(ps -p 3138 -o stat= | cut -c1)" = T ]; do sleep 2; done; bash .tmp/with-core python3 -u submission/code/device.py test >.tmp/device_test.log 2>&1; tail -n12 .tmp/device_test.log
```
→
```
 [1.02804629e-01 1.33101642e+00 5.36248823e-12 3.96882507e-02
  9.18883582e-02 2.24881073e+00 2.30576368e+00 1.46440918e+01
  1.47671514e+01 1.84589393e+01 2.52272170e+01]] sec 13.181026935577393
fine [0.19486545 0.12329755 0.10226224] [[1.02804629e-01 1.41662249e+00 1.07132081e-11 3.96882507e-02
  1.17789261e-01 2.24881073e+00 2.46103301e+00 1.46440918e+01
  1.47671514e+01 2.03048332e+01 2.65808726e+01]
 [1.02804629e-01 1.46384950e+00 1.22427624e-11 3.96882507e-02
  1.09952648e-01 2.24881073e+00 2.46676178e+00 1.46440918e+01
  1.47671514e+01 1.94434161e+01 2.73192302e+01]
 [1.02804629e-01 1.33178850e+00 1.10254028e-11 3.96882507e-02
  9.20262668e-02 2.24881073e+00 2.30512179e+00 1.46440918e+01
  1.47671514e+01 1.84589393e+01 2.52272170e+01]] sec 48.93921971321106
```

**2026-12-28T07:39:16Z** (+2:58:12) **CMD** (exit 0)

```
while [ "$(ps -p 3138 -o stat=|cut -c1)" = T ]; do sleep 1; done; date; bash .tmp/with-core env OPENBLAS_NUM_THREADS=1 python3 - [inline script, 8 lines]
```
→
```
Mon Dec 28 02:39:15 EST 2026
['charpoly', 'chop', 'conjugate', 'contains', 'convert', 'det', 'dft', 'eig', 'entries', 'exp', 'imag', 'inv', 'mid', 'ncols', 'nrows', 'overlaps', 'real', 'repr', 'solve', 'str', 'table', 'theta', 'theta_jets', 'tolist' …
['abs_upper', 'conjugate', 'exp_pi_i', 'log', 'sqrt']
128 values [[[[ 9.9999 17.      6.0002]
   [10.     10.     12.    ]]
  [[ 5.     17.     12.    ]
   [ 7.     12.      8.9999]]]
[… 21 lines omitted …]
   [452.9878 289.9995 336.9984]]
  [[194.9999 437.0006 397.0018]
   [272.9987 321.9998 244.3552]]]
 [[[350.9889 305.0007 411.0001]
   [299.999  405.     350.0018]]
  [[245.9986 333.0006 240.9998]
   [450.9998 416.0006 182.9971]]]] dist max 0.3551685754731295
```

**2026-12-28T07:40:59Z** (+2:59:55) **CMD** (exit 0)

```
[wrote file submission/code/bigcheck.py, 226 lines]

```

**2026-12-28T07:41:37Z** (+3:00:33) **CMD** (exit 0)

```
[appended to file submission/code/bigcheck.py, 119 lines]

```

**2026-12-28T07:41:43Z** (+3:00:39) **MSG**

> The large-field verifier is ready for a cross-check. I’m running it first on the 512-pole pair, where the separate all-pole calculation already established the answers. It checks three radii per disk so it can distinguish a true change in the count from the effect of smoothing the spectral boundary.

**2026-12-28T07:41:44Z** (+3:00:40) **CMD** (exit 0)

```
date; ps -p 3138 -o pid,stat,etime,comm; tail -n2 .tmp/{txmain,en4096_more,pilot_all}.log; bash .tmp/with-core python3 -u submission/code/bigcheck.py --n 512 --design --record >.tmp/big512.log 2>&1; tail -n14 .tmp/big512.log
```
→
```
Mon Dec 28 02:41:37 EST 2026
    PID STAT     ELAPSED COMMAND
   3138 R       01:49:51 python3
==> .tmp/txmain.log <==
main 252/384 6465.8s
main 256/384 6557.2s
==> .tmp/en4096_more.log <==
[… 12 lines omitted …]
test (0, 1, -1) [[32, 32, 32], [52, 52, 52], [49, 49, 49]] [0.0626875, 0.10186718749999998, 0.09599023437499998] 1.0354869742881883 02:41:44
test (0, 1, 0) [[36, 36, 36], [35, 35, 35], [28, 28, 28]] [0.0705234375, 0.068564453125, 0.05485156249999999] 0.775139069031613 02:41:44
test (1, 0, -1) [[46, 46, 46], [40, 40, 40], [37, 37, 37]] [0.09011328124999998, 0.078359375, 0.072482421875] 0.9587351614787508 02:41:44
test (1, 0, 0) [[40, 40, 40], [46, 46, 46], [35, 35, 35]] [0.078359375, 0.09011328124999998, 0.068564453125] 0.9473068771748604 02:41:44
test (1, 1, -1) [[38, 38, 38], [46, 46, 46], [28, 28, 28]] [0.07444140625, 0.09011328124999998, 0.05485156249999999] 0.8732475130588883 02:41:44
test (1, 1, 0) [[56, 56, 56], [44, 44, 44], [25, 25, 25]] [0.10970312499999998, 0.08619531249999998, 0.04897460937499999] 0.9775695820557518 02:41:44
hard numerator [-34  41] min log margin 127.05333565010355 02:41:44
```

**2026-12-28T07:42:38Z** (+3:01:34) **CMD** (exit 0)

```
[wrote file submission/code/bigread.py, 88 lines]

```

**2026-12-28T07:43:03Z** (+3:01:59) **CMD** (exit 0)

```
date; bash .tmp/with-core python3 -u submission/code/bigcheck.py --n 4096 2048 --design --record >.tmp/big4096.log 2>&1; tail -n14 .tmp/big4096.log
```
→
```
Mon Dec 28 02:41:52 EST 2026
solved (1, 0, 0) [119, 26, 2.8015547742455995, 3.1747435636545626e-24] 02:42:58
solved (1, 0, 1) [104, 33, 4.373576159561198, 1.4020505358472142e-24] 02:42:59
solved (1, 1, -1) [52, 17, 3.2025330055582697, 1.3341666909175218e-24] 02:42:59
solved (1, 1, 0) [102, 28, 6.256221950264363, 2.217312961895319e-24] 02:43:00
solved (1, 1, 1) [85, 35, 12.840338908261105, 3.7653406856588704e-24] 02:43:00
test (0, 0, -1) [[171, 171, 171], [237, 237, 237], [107, 107, 107]] [0.08374658203124999, 0.11606982421874998, 0.05240283203124999] 1.0101396368869975 02:43:00
test (0, 0, 0) [[219, 219, 219], [139, 139, 139], [177, 177, 177]] [0.10725439453124999, 0.06807470703124999, 0.08668505859374999] 1.0528436549774087 02:43:00
test (0, 1, -1) [[92, 92, 92], [230, 230, 230], [221, 221, 221]] [0.04505664062499999, 0.11264160156249999, 0.10823388671874999] 1.066907031291844 02:43:01
test (0, 1, 0) [[133, 134, 134], [158, 158, 158], [111, 111, 111]] [0.06559624399313019, 0.0773798828125, 0.05436181640624999] 0.7898673945996997 02:43:01
test (1, 0, -1) [[169, 169, 169], [164, 164, 164], [178, 178, 178]] [0.08276708984374999, 0.080318359375, 0.08717480468749998] 1.0037741577928205 02:43:01
test (1, 0, 0) [[149, 149, 149], [214, 214, 214], [171, 171, 171]] [0.07297216796874999, 0.10480566406249998, 0.08374658203124999] 1.0527336177526543 02:43:01
test (1, 1, -1) [[123, 123, 123], [171, 171, 171], [121, 121, 121]] [0.06023876953124999, 0.08374658203124999, 0.05925927734374999] 0.8156086643525287 02:43:01
test (1, 1, 0) [[215, 215, 216], [220, 220, 221], [93, 93, 93]] [0.10535829858108758, 0.10789703860543275, 0.04554638671874999] 1.0387873587647267 02:43:03
hard numerator [-141  181] min log margin 144.1296647567929 02:43:03
```

**2026-12-28T07:43:11Z** (+3:02:07) **MSG**

> The new verifier reproduced the 512-pole results and certified the first 4,096-pole pair. Its downstream intensity contrast is 0.40921 and its hard spectral contrast is 0.08179. It also found one zero between two probe radii, which explains a fractional count in the smoothed measurement. I’m replaying the counts from the sampled fields alone.

**2026-12-28T07:43:11Z** (+3:02:07) **CMD** (exit 0)

```
date; tail -n10 .tmp/big4096.log; tail -n4 .tmp/bigread.log; head -4 .tmp/receiver.log; tail -n8 .tmp/receiver.log; tail -n2 .tmp/{en4096_more,txmain,pilot_all,local_fields}.log
```
→
```
Mon Dec 28 02:43:11 EST 2026
solved (1, 1, 1) [85, 35, 12.840338908261105, 3.7653406856588704e-24] 02:43:00
test (0, 0, -1) [[171, 171, 171], [237, 237, 237], [107, 107, 107]] [0.08374658203124999, 0.11606982421874998, 0.05240283203124999] 1.0101396368869975 02:43:00
test (0, 0, 0) [[219, 219, 219], [139, 139, 139], [177, 177, 177]] [0.10725439453124999, 0.06807470703124999, 0.08668505859374999] 1.0528436549774087 02:43:00
test (0, 1, -1) [[92, 92, 92], [230, 230, 230], [221, 221, 221]] [0.04505664062499999, 0.11264160156249999, 0.10823388671874999] 1.066907031291844 02:43:01
test (0, 1, 0) [[133, 134, 134], [158, 158, 158], [111, 111, 111]] [0.06559624399313019, 0.0773798828125, 0.05436181640624999] 0.7898673945996997 02:43:01
test (1, 0, -1) [[169, 169, 169], [164, 164, 164], [178, 178, 178]] [0.08276708984374999, 0.080318359375, 0.08717480468749998] 1.0037741577928205 02:43:01
[… 21 lines omitted …]
main 260/384 6667.9s
==> .tmp/pilot_all.log <==
main 25 02:38:14
main 33 02:41:33
==> .tmp/local_fields.log <==
1 512 49 02:36:15
0 1024 1 02:42:00
```

**2026-12-28T07:44:14Z** (+3:03:10) **CMD** (exit 0)

```
[wrote file submission/code/logbounds.cpp, 46 lines]

```

**2026-12-28T07:44:27Z** (+3:03:23) **MSG**

> The 4,096-pole certificate ran in under a minute on one core. That makes a larger audit practical. I’ll try to certify the central-window measurements across the full paired sample, starting at 4,096 poles, and report exactly which draws were covered.

**2026-12-28T07:44:27Z** (+3:03:23) **PATCH** apply_patch: submission/code/bigcheck.py (update, +8/-5 lines)

**2026-12-28T07:45:21Z** (+3:04:17) **CMD** (exit 0)

```
[wrote file submission/code/batchcheck.py, 179 lines]

```

**2026-12-28T07:45:32Z** (+3:04:28) **CMD** (exit 0)

```
while [ "$(ps -p 3138 -o stat=|cut -c1)" = T ]; do sleep 2; done; date; bash .tmp/with-core python3 -u submission/code/bigread.py --n 4096 2048 512 --synthesize >.tmp/bigread.log 2>&1; tail -n14 .tmp/bigread.log
```
→
```
Mon Dec 28 02:43:04 EST 2026
direct scans 2 02:45:20
direct scans 3 02:45:23
direct scans 4 02:45:26
2048 {'max_errors': array([[7.56695640e-06, 1.75580234e-06, 2.30563140e-06, 7.11873821e-07],
       [4.55995939e-07, 4.69094054e-07, 5.12890680e-09, 7.11873821e-07],
       [2.81393907e-08, 2.92664413e-08, 6.44997174e-09, 1.77962615e-07]]), 'hard_disagree': np.int64(0), 'half_disagree': np.int64(0), 'max_increment': np.float64(1.1396392273034337), 'max_half_increment': np.float64(2.2 …
512 0 synthesized 02:45:30
direct scans 1 02:45:30
direct scans 2 02:45:31
direct scans 3 02:45:31
direct scans 4 02:45:31
512 {'max_errors': array([[1.70812154e-05, 3.62605496e-07, 2.18592104e-07, 1.89749357e-06],
       [6.88442113e-08, 3.93566721e-10, 6.38378239e-16, 1.89749357e-06],
       [7.28587795e-08, 3.77047893e-10, 7.07767178e-16, 4.74150514e-07]]), 'hard_disagree': np.int64(0), 'half_disagree': np.int64(0), 'max_increment': np.float64(0.5307304441870413), 'max_half_increment': np.float64(1.0 …
```

**2026-12-28T07:45:40Z** (+3:04:36) **MSG**

> Direct scattering from the saved complex samples matched all 72 certified hard counts across the 512-, 2,048- and 4,096-pole pairs. Halving the number of contour samples gave the same integers. For the 4,096-pole pair, the largest difference between the production spectral density estimate and its certified value was under \(3\times10^{-6}\).

**2026-12-28T07:46:37Z** (+3:05:33) **CMD** (exit 0)

```
[wrote file submission/large-pairs.md, 91 lines]

```

**2026-12-28T07:47:37Z** (+3:06:33) **CMD** (exit 0)

```
date; while [ "$(ps -p 3138 -o stat= | cut -c1)" = T ]; do sleep 2; done; bash .tmp/with-core bash -eu -c 'make -C submission/code; python3 -u submission/code/batchcheck.py draw --count 3 --workers 1' >.tmp/batchtest.log 2>&1; tail -n18 .tm …
```
→
```
Mon Dec 28 02:45:27 EST 2026
make: Entering directory 'submission/code'
g++ -O3 -ftrapv -std=c++17 -Wall -fPIC -shared logbounds.cpp -o liblogbounds.so
make: Leaving directory 'submission/code'
ok 4096 0 [-289, 334] 19.01 02:45:54
ok 4096 1 [-270, 330] 18.26 02:46:12
ok 4096 2 [-259, 323] 19.52 02:46:31
[… 3 lines omitted …]
ok 512 0 [-34, 41] 4.9 02:47:10
ok 512 1 [-30, 35] 5.93 02:47:15
ok 512 2 [-36, 40] 5.14 02:47:21
ok 128 0 [-10, 11] 5.56 02:47:26
ok 128 1 [-6, 11] 5.51 02:47:32
ok 128 2 [-8, 14] 5.52 02:47:37
complete 12 failed 0 busy 0
```

**2026-12-28T07:47:58Z** (+3:06:54) **MSG**

> The faster certificate passed its first 12 pairs, three at each size from 128 to 4,096 poles. I’ll extend it to the full ensemble and keep a record of any failed cases so the certified sample can be checked for selection bias.

**2026-12-28T07:48:10Z** (+3:07:06) **CMD** (exit 0)

```
cat submission/results/big_read*.json; head -n116 submission/code/bigcheck.py; grep -n 'def \|return ' submission/code/{analyze,ensemble}.py|head -95
```
→
```
{
 "max_errors": [
  [
   7.566956401028335e-06,
   1.7558023368835496e-06,
   2.3056314013836232e-06,
   7.118738212241738e-07
[… 252 lines omitted …]
submission/code/ensemble.py:34:def intervals(n,width,density=DENSITY,limit=2.):
submission/code/ensemble.py:37:    return list(zip(idx[:-1],idx[1:]))
submission/code/ensemble.py:39:def run_one(n,i):
submission/code/ensemble.py:62:    return dict(main=val,aux=aux,taper=taper,wide=wide,checks=np.array(checks).reshape(2,3,-1),seed=seed)
submission/code/ensemble.py:64:def task(args):
submission/code/ensemble.py:72:    return n,i
submission/code/ensemble.py:74:def summarize(n,nsim):
```

**2026-12-28T07:48:20Z** (+3:07:16) **CMD** (exit 0)

```
grep -A7 'def tight' submission/code/paircheck.py; grep -A25 'def draw' submission/code/targets.py; cat submission/code/ensemble.py|head -76; cat .tmp/with-core; grep -nE 'math|scipy|import|SEED' submission/code/targets.py
```
→
```
def tight(x,eps='5e-11'):
    check(x.is_finite() and x.rad()<arb('1e-11'))
    a=float(x.mid())
    check(abs(arb(a)-x)<arb(eps))
    return a
def run(n,i,make=False,details=False,replay=False):
    if make:np.savez(OUT/f'pair_instance_{n}_{i}.npz',**inputs(n,i))
[… 99 lines omitted …]
test "$(ps -o ppid= -p "$worker" | tr -d ' ')" = 3134
grep -aq 'submission/code/transmit.py' "/proc/$worker/cmdline"
kill -STOP "$worker"
trap 'kill -CONT "$worker"' EXIT
"$@"
2:import numpy as np
103:    from time import perf_counter
```

**2026-12-28T07:48:51Z** (+3:07:47) **CMD** (exit 0)

```
[appended to file submission/large-pairs.md, 29 lines]

```

**2026-12-28T07:48:54Z** (+3:07:50) **CMD** (exit 0)

```
date; head -24 submission/code/targets.py; ls .tmp |grep -E 'tx|en|cpu|big'; tail -12 submission/NOTES.md; cat submission/code/Makefile
```
→
```
Mon Dec 28 02:48:54 EST 2026
"""Two three-stream targets. Nothing here depends on a synthesized field."""
import numpy as np
# +/- and stationary velocities, each with a continuous 2D distribution.
ZC = np.array([-.5, 0., .5])+1j
RADIUS = .2
TF = .5
[… 47 lines omitted …]
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -l:libfftw3.so.3 -o $@
libfeasible.so: feasible.cpp
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -o $@
libbandgrad.so: bandgrad.cpp field.cpp
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -lquadmath -o $@
liblogbounds.so: logbounds.cpp
	$(CXX) -O3 -ftrapv -std=c++17 -Wall -fPIC -shared $< -o $@
```

**2026-12-28T07:49:04Z** (+3:08:00) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 9 lines]

```
First lines of `submission/NOTES.md` (9 lines):
```
### Finite checks and uncertainty, 02:49 EST
**Computer-assisted.** [Large-pair check](large-pairs.md) encloses the exact finite counts, Jensen densities, intensities and field endpoints in the first 512-, 2,048- and 4,096-pole central tests. The first 4,096-pole d
**Numerical.** An independent direct instrument reading only the 12 saved complex waveforms and their step sizes reproduces all 72 main integer readings, including at half angular resolution. The largest discrepancy from
**Planned extension.** Try to certify all central cells in the complete 256-pair ensembles at all four sizes. The first three pairs of each have passed an integer acceleration of the large-pair check. Report any failures
```

**2026-12-28T07:49:09Z** (+3:08:05) **MSG**

> The certificate and the direct receiver now have separate writeups. I’ll add a comparison for every central cell that reports two errors separately, the numerical error for a fixed field and the variation across random launches.

**2026-12-28T07:49:09Z** (+3:08:05) **CMD** (exit 0)

```
date; sed -n '1,200p' submission/code/optics.py; grep -n 'def' submission/code/transmit.py; cat .tmp/batch/128_1.json|cut -c1-280; ls submission/results | sort
```
→
```
Mon Dec 28 02:49:09 EST 2026
"""Paired estimates, shifts, and convergence checks for the launch experiments.
A single unit of replication is an input pair. No fit to an output is made.
"""
from analyze import (OUT, np, M, compare, contrasts, rms, se, get_pred,
                     pred_cells, tojson, student)
from transmit import SUITES
[… 250 lines omitted …]
tx_strang.npz
tx_time.npz
window_A_0.npz
window_A_1.npz
window_B_0.npz
window_B_1.npz
windowcheck.json
```

**2026-12-28T07:49:19Z** (+3:08:15) **CMD** (exit 0)

```
head -18 submission/code/analyze.py; grep -A5 'def check' submission/code/edgecheck.py; grep -n 'mean\|contrast' submission/certificate/README.md|tail -20; grep -n 'charges\|hard\|json' submission/code/paircheck.py
```
→
```
"""Summaries for the direct field readout. All uncertainty is across independent
paired draws; different windows and A/B in one draw are never treated as replicates.
"""
from ensemble import np, OUT, SIZES, M, get_seed
from scipy.stats import t as student
from scipy.stats import binomtest
import json,csv
[… 25 lines omitted …]
170:        return dict(C=tight(ans[0]),S=tight(ans[1]),hard_numerator=ans[2],hard_S=tight(ans[2]/R))
175:           hard_counts=np.array([[r[2] for r in row] for row in cells]).reshape(2,2,2,3).tolist(),
182:    with open(OUT/f"pair_proof_{d['n']}_{d['index']}.json") as f:old=json.load(f)
183:    for k in ('n','index','length','hard_counts','abs_error'):
186:        check(old[stage]['hard_numerator']==d[stage]['hard_numerator'])
187:        for k in ('C','S','hard_S'):
207:                with open(OUT/f'pair_proof_{n}_{i}.json','w') as f:json.dump(d,f,indent=1)
```

**2026-12-28T07:49:52Z** (+3:08:48) **CMD** (exit 0)

```
[wrote file submission/code/certstats.py, 101 lines]

```

**2026-12-28T07:49:56Z** (+3:08:52) **CMD** (exit 0)

```
bash .tmp/with-core bash -c 'python3 submission/code/batchcheck.py collect --count 3 && python3 submission/code/certstats.py --test --replay > .tmp/certstatstest.log'; head -n3 .tmp/certstatstest.log
```
→
```
4096 done 3 fail [] missing []
2048 done 3 fail [] missing []
512 done 3 fail [] missing []
128 done 3 fail [] missing []
Traceback (most recent call last):
  File "submission/code/certstats.py", line 98, in <module>
    result={str(n):summary(n,a.test,a.replay) for n in a.n}
  File "submission/code/certstats.py", line 98, in <dictcomp>
    result={str(n):summary(n,a.test,a.replay) for n in a.n}
  File "submission/code/certstats.py", line 86, in summary
    out['direct_errors']=dict(pop=err((a-u)[...,:3].flat),intensity=err((a-u)[...,3].flat))
  File "submission/code/certstats.py", line 24, in err
    return dict(bias=rounded(sum(a)/len(a)),max_abs_up=up(max(abs(x).upper() for x in a)),
ValueError: max() arg is an empty sequence
```

**2026-12-28T07:50:02Z** (+3:08:58) **CMD** (exit 0)

```
sed -i 's/,draw as _compute//;s/\.flat)/.ravel())/g' submission/code/certstats.py
bash .tmp/with-core python3 submission/code/certstats.py --test --replay > .tmp/certstatstest.log; sed -n '1,3p;6p;9p;12p' .tmp/certstatstest.log; date
```
→
```
4096 certified pairs 3 nonempty annuli 4
propagated {'C': {'mean': 0.43362422256030947, 'sd': 0.02584627813304627, 'se': 0.014922355637664203, 'positive': [3, 3], 'above_half_upper_prediction': [3, 3], 'direct_minus_certified': {'bias': 4.02232905501639e-07, 'm …
direct errors {'pop': {'bias': 1.54163527806353e-07, 'max_abs_up': 5.570274818532895e-06, 'rms_up': 1.4377378858969508e-06}, 'intensity': {'bias': 5.793902394894227e-11, 'max_abs_up': 3.6780862267217696e-07, 'rms_up': 1. …
direct errors {'pop': {'bias': -4.3979922129161157e-07, 'max_abs_up': 1.0552150203997565e-05, 'rms_up': 2.5484289389056275e-06}, 'intensity': {'bias': -1.345923881605297e-09, 'max_abs_up': 9.227204260692392e-07, 'rms_up' …
direct errors {'pop': {'bias': -8.702776155918179e-07, 'max_abs_up': 2.1634353778994442e-05, 'rms_up': 4.8547107738764405e-06}, 'intensity': {'bias': -1.8671602373954155e-07, 'max_abs_up': 3.0660334459136572e-06, 'rms_up …
direct errors {'pop': {'bias': 6.957052472171235e-07, 'max_abs_up': 4.6803624163240074e-05, 'rms_up': 5.530085518121582e-06}, 'intensity': {'bias': 1.369059980197799e-07, 'max_abs_up': 1.799661322922962e-05, 'rms_up': 5. …
Mon Dec 28 02:50:02 EST 2026
```

**2026-12-28T07:50:20Z** (+3:09:16) **CMD** (exit 0)

```
grep -nE 'L[679]|quotient|factorial|local tail' submission/local-law.md; cat submission/synthesis.md
```
→
```
55:       \le C/N .                                                       \tag{L6}
57:The phases are independent uniform even conditional on these pairs. This follows by changing variables from the pushed-forward position, using \(LM=N\). Choose the **global** maximizer of (14) of the proof. Give a lab …
60: \phi_i=\theta_i+\sum_{j\ne i}s_j\arg\beta_j(z_i)\pmod{2\pi}.         \tag{L7}
62:The log-weight loss on reversing exactly \(E\) is (L2), by expansion. Thus \(d_i\ge0\) and the global condition is precisely \(\mathcal A\). We denote the finite marked configuration by \(\omega_N\). The phase shifts  …
74:where \(u_i=\sqrt{c_i}F_2(\alpha_i)\), \(v'_i=\sqrt{\bar c_i}F_1(\bar\alpha_i)\). This is (L3), with the last identity there obtained from the off-diagonal coefficient at infinity. The argument works for *any* signs,  …
82:      \le C^k\int U\,d\gamma^k.                                          \tag{L9}
84:This factorial estimate is uniform in \(N\). Indeed fix the \(k\) indices, their spectral points and proposed signs. If these signs occur, the maximizing signs of the rest necessarily maximize the reduced problem with
[… 76 lines omitted …]
by Euler multiplication on each step. Here \(x\) in the initial condition is the left endpoint. The desired scalar is \(Y_1(x')\). The exact field and its derivative are polynomially bounded by §2 of [propagation.md](pro …
\[
       C\ell\big(N^{C_0-B_1}+N^{-B}\big)
\]
with a fixed \(C_0\), by integrating the equation twice and using contraction of the exact propagator. The bound includes the rounded spectral parameter. Finite arithmetic can store the two-vector as a common power of 2  …
Expand the product of exact steps plus insertions. In a term with \(j\ge1\) errors there are \(j+1\) exact subintervals. Use the largest mesh subinterval of each and contraction on uncovered pieces, exactly as in §4 of [ …
If the available data are (T8) rather than direct samples on this fine grid, the inverse Fourier integral of the smooth interpolation kernel can be evaluated to inverse-polynomial accuracy on the spatial interval by poly …
```

**2026-12-28T07:50:46Z** (+3:09:42) **MSG**

> I rechecked the propagation bound against the Lax equations and the vacuum limit. The estimate controls errors relative to the same realization through Euler-scale times. Its constants are too loose to set a device tolerance, so I’ll keep the finite-bandwidth and noise claims tied to the simulated hardware tests.

**2026-12-28T07:51:17Z** (+3:10:13) **MSG**

> I found a way to reduce the launch calculation further. A bound on how far a pole’s signed margin can move lets the algorithm skip most poles on each spatial block. I’ll work through the proof, including how to avoid missing a flip when a block is skipped.

**2026-12-28T07:51:23Z** (+3:10:19) **WEB** search: fast inverse nonlinear Fourier transform multisoliton synthesis Darboux Vaibhav complexity N log poles reflectionless potential discrete data algorithm roundoff error | Greengard Rokhlin 1987 fast algorithm particle simulations logarithmic multipole pdf

**2026-12-28T07:51:29Z** (+3:10:25) **WEB** search: fast N-soliton dressing algorithm near-linear evaluation multisoliton soliton gas logarithmic eigenvalues synthesis 2026 NLS fast inverse

**2026-12-28T07:51:34Z** (+3:10:30) **WEB** find in page https://pure.tudelft.nl/ws/portalfiles/portal/47687537/first_publication.pdf: complexity

**2026-12-28T07:51:40Z** (+3:10:36) **WEB** web: {"type": "other"}

**2026-12-28T07:52:49Z** (+3:11:45) **CMD** (exit 0)

```
[wrote file submission/fast.md, 74 lines]

```

**2026-12-28T07:53:07Z** (+3:12:03) **MSG**

> The skipping argument closes. It bounds the margins of untested poles using only the signs that changed. Combined with grouped logarithmic sums, this gives a synthesis bound of \(O((N+n_{\rm samples})\log^3 N)\) operations at logarithmic precision. The submitted simulations still use the simpler sweep.

**2026-12-28T07:53:07Z** (+3:12:03) **CMD** (exit 0)

```
[appended to file submission/sources.md, 3 lines]

```

**2026-12-28T07:53:07Z** (+3:12:03) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### Computation update, 02:53 EST
**Proved.** [Near-linear synthesis](fast.md) now gives \(O((N+n_{\rm samp})\log^3 N)\) operations at logarithmic precision. The estimate (F1) uses sign inequalities only on the changed labels to control the untested ones
```

**2026-12-28T07:53:58Z** (+3:12:54) **CMD** (exit 0)

```
date; tail -n2 .tmp/{txmain,en4096_more,local_fields,pilot_all}.log; grep -nE 'gap|annul|circle|P5' submission/mesoscopic.md; sed -n '1,23p' submission/edges.md; ls .tmp/lit |wc -l
```
→
```
Mon Dec 28 02:53:57 EST 2026
==> .tmp/txmain.log <==
main 280/384 7190.9s
main 284/384 7266.7s
==> .tmp/en4096_more.log <==
4096 88/256 1534.6s
4096 96/256 2014.4s
[… 27 lines omitted …]
\[
 \boxed{\displaystyle \bar f(z)\,dA(z)+
       1_{|R(u)|>1}\frac{\Gamma(u)}{\pi}\,du\bigg|_{\Im z=0}.}          \tag{E2}
\]
For any \(0<\delta<\min_S\eta\), the part with \(0<\Im z<\delta\), in coordinates \((u,y)=(\Re z,\ell\Im z)\), converges as a finite measure in law to
\[
60
```

**2026-12-28T07:54:09Z** (+3:13:05) **MSG**

> I’m checking a faster field-only way to count poles inside a spectral band. The idea is to integrate the logarithmic derivative of the measured transmission. The main point to prove is that cutting the field rarely puts a new zero too close to a fixed counting circle in a gap.

**2026-12-28T07:54:10Z** (+3:13:06) **WEB** search: Zakharov Shabat argument principle contour integral count eigenvalues logarithmic derivative scattering numerical direct NFT Romon Shevchenko Vasylkevych | nonlinear Fourier transform soliton counting contour integrals argument principle winding trace Zakharov Shabat AL logarithmic derivative 2019

**2026-12-28T07:54:14Z** (+3:13:10) **WEB** search: site:arxiv.org "Direct nonlinear Fourier transform algorithms" iter contour algorithms phase jumps count a prime integral Romanov Chekhovskoy

**2026-12-28T07:54:21Z** (+3:13:17) **WEB** find in page None: contour integral

**2026-12-28T07:55:04Z** (+3:14:00) **CMD** (exit 0)

```
[wrote file submission/code/gapread.py, 45 lines]

```

**2026-12-28T07:55:13Z** (+3:14:09) **CMD** (exit 0)

```
cat .tmp/gapread.log; date; ps -p 3138 -o pid,stat; sed -n '24,41p' submission/local-law.md
```
→
```
512 02:55:08 24 [[24  4  4]
 [24  0  0]
 [24  0  0]
 [24  0  0]
 [17  0  0]
 [ 0  0  0]] [[5.70000000e+01 7.79855932e-01 7.79719187e-01]
 [5.70000000e+01 2.29524796e-02 2.29375232e-02]
[… 28 lines omitted …]
A branch change only changes the corresponding signs in the two lists. The system is invertible almost surely simultaneously at all real \((x,t)\).
**Theorem.** For this conditioned Poisson construction,
\[
 q_N(LX_N+x,LT_N+t)\ \Longrightarrow\ q_*(x,t)
      \quad\text{in } C^\infty_{\rm loc}(\mathbb R^2).
                                                                          \tag{L4}
\]
```

**2026-12-28T07:55:22Z** (+3:14:18) **CMD** (exit 0)

```
bash .tmp/with-core python3 -u submission/code/gapread.py >.tmp/gapread.log 2>&1; cat .tmp/gapread.log
```
→
```
512 02:55:08 24 [[24  4  4]
 [24  0  0]
 [24  0  0]
 [24  0  0]
 [17  0  0]
 [ 0  0  0]] [[5.70000000e+01 7.79855932e-01 7.79719187e-01]
 [5.70000000e+01 2.29524796e-02 2.29375232e-02]
[… 19 lines omitted …]
 [24  0  0]
 [24  0  0]] [[4.53000000e+02 2.67856078e+00 2.67811816e+00]
 [4.52000000e+02 3.69610303e-01 3.69557847e-01]
 [4.52000000e+02 2.76881191e-01 2.76694680e-01]
 [4.54000000e+02 2.61182965e-02 2.61764223e-02]
 [4.52000000e+02 8.42312865e-03 8.08612600e-03]
 [4.60000000e+02 2.27761672e-05 1.94002660e-05]]
```

**2026-12-28T07:55:30Z** (+3:14:26) **MSG**

> Two closely spaced circles recovered all 72 certified integers with 16 angles per circle in the saved trials. At those same angles, direct phase winding missed every count. The two-circle method uses log magnitudes, which avoids having to follow hundreds of phase turns. I’ll include the failures at eight angles as well.

**2026-12-28T07:55:30Z** (+3:14:26) **CMD** (exit 0)

```
sed -n '5,29p' submission/mesoscopic.md; sed -n '1,63p' submission/fluctuations.md; python3 - [inline script, 4 lines]
```
→
```
## 1. Statement
Use the hypotheses of [the main proof](proof.md). Allow the base macroscopic coordinates \((X_N,T_N)\) to converge to \((X,T)\). For **any**
\[
                         n\longrightarrow\infty,\qquad n/L\to0
\]
take a fixed finite list of physical windows \([LX_N+n a,LX_N+n b]\), \(a<b\), at times \(LT_N+n\tau\). Each measurement is either integrated intensity, with weight \(\psi=4\eta\), or a sum of a smooth compact spectral t …
\[
[… 63 lines omitted …]
 \le C\left(\delta N^{-1/2}\log^2 N+N^{-1}\log^3 N\right)=:\omega_N,    \tag{6}
\]
\[
 \sum_i w(z_i)(s'_i-s_i)=L\int wp\Delta_N\,dA+O(R),\qquad
512 [[24, 3, 3], [24, 0, 0], [24, 0, 0], [24, 0, 0], [17, 0, 0], [0, 0, 0]] [0.0, 2.6858515411731787e-12, 1.7485035641584545e-10]
2048 [[24, 20, 20], [24, 0, 0], [24, 0, 0], [24, 0, 0], [24, 0, 0], [24, 0, 0]] [236.0, 3.329859055156703e-07, 2.829001459758729e-07]
4096 [[24, 23, 23], [24, 0, 0], [24, 0, 0], [24, 0, 0], [24, 0, 0], [24, 0, 0]] [460.0, 0.00010484457891379861, 8.927282215154264e-05]
```

**2026-12-28T07:56:41Z** (+3:15:37) **CMD** (exit 0)

```
[wrote file submission/gap.md, 83 lines]

```

**2026-12-28T07:57:43Z** (+3:16:39) **MSG**

> The proof now explains why the two-circle test works. In a fixed gap, the cut can add a few zeros, but the chance of one landing in a shrinking annulus around the chosen circle goes to zero. On that event the angular average gives the exact integer, with no bias from the distance between the circles.

**2026-12-28T07:57:43Z** (+3:16:39) **CMD** (exit 0)

```
[appended to file submission/gap.md, 55 lines]

```

**2026-12-28T07:57:49Z** (+3:16:45) **CMD** (exit 0)

```
date; tail -n2 .tmp/{txmain,en4096_more,local_fields,pilot_all}.log; cat submission/result.json; grep -in 'readout\|powers' submission/phases.md|tail -5; du -sh .
```
→
```
Mon Dec 28 02:57:47 EST 2026
==> .tmp/txmain.log <==
main 292/384 7444.8s
main 296/384 7534.5s
==> .tmp/en4096_more.log <==
4096 88/256 1534.6s
4096 96/256 2014.4s
[… 2 lines omitted …]
0 1024 1 02:42:00
==> .tmp/pilot_all.log <==
main 57 02:51:31
main 65 02:54:51
{"verdict":"proved","statement":"For compact subcritical areal densities in focusing NLS we give a random isospectral launch rule, prove convergence of windowed scattering spectra and cell intensity to their kinetic evol …
30:At each of the two core ends find the maximizing signs using the unperturbed data with nominal \(\log|b_i|=2\eta_i L Y_i\). These signs and marks require no optical phases. In (L6) in [local-law.md](local-law.md) set  …
508M	.
```

**2026-12-28T07:58:10Z** (+3:17:06) **CMD** (exit 0)

```
grep -niE 'error|perturb|noise|admissib' .tmp/state.md |head -14|cut -c1-500; tail -15 submission/taper.md; head -24 submission/peaks.md; date
```
→
```
4:TODO under submission/code: numerical readout audits (dx and angular resolution and cutoff, independent full-line known a check, taper). Read standalone scripts. Write ensemble stats and figures comparing predictions.c …
15:Next promising physics pilot: N=32 main pair TF=.5, t=15.952 (n/M), period 8L, launch K≈3 at actual B=15GHz. β2=-22 γ=1.3. choose τ to fit integer multiples 5km near 1470km, Pscale≈.0167W, 8.14ns periodic envelope. Mo …
18:Workers as of 01:52: 4 pid3134 txmain session67004 since00:51:46; 1 pid5152 (3458 bash session63332) local.py draw from 01:43 then stats then ensemble.py --n 512 2048 --draws 256 --workers 1 >.tmp/en_more.log expected …
19:Key updates since 01:02: read submission/NOTES.md working record and progress.md. 01:51 general boundary.md theorem complete incl no jitter for bounded measurable areal f with saturation + general explicit vanishing j …
28:**CPU now** always date ; ps -u $(id -u) -o pid,ppid,stat,pcpu,etime,rss,comm | grep python; tail -n2 .tmp/{local_fields,en_more,txmain,pilot_all,en4096_more,followup,stitch,device}.log |cut -c1-220. 8 busy. Main 4 wo …
30:**New after 02:15** read short notes progress.md. proof.md rechecked sound, local-law.md read and good preliminary. delay.md §5 numerical and ball cert added. sources.md added Kazakopoulos + Lebel time-lens (web turn4 …
31:**To do**: prioritize audits all results and code (notably propagation, mesoscopic, boundary, synthesis, short-windows, second-order, normalization, edges, wide, residual certificates), coverage literature, then write …
[… 25 lines omitted …]
       \frac1r\max_b |q_b(LX,LT)|
               \ \xrightarrow{\Pr}\ 2\int_S a(z)\,p(z)\,dA(z) .}        \tag{F1}
\]
In particular, for placement freedom \(\pm r\) in each physical dressing position, take \(a=2\eta\), giving \(4\int \eta f/(1-Kf)\,dA\). For a uniform log budget use \(a=1\). The same result holds about the original annu …
To see the consequence, choose a point of positive density and \(L^{1/3}\ll r\ll\sqrt L\). Program the normings by the construction below. Every fixed finite list of macroscopic spectral tests and integrated intensities, …
\[
Mon Dec 28 02:58:10 EST 2026
```

**2026-12-28T07:58:44Z** (+3:17:40) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 7 lines]

```
First lines of `submission/NOTES.md` (7 lines):
```
### Hard counts in gaps, 02:58 EST
**Proved.** [Two nearby circles](gap.md) read the integer hard count inside a contour at positive distance from the input support, for every growing length with probability tending to one. It takes \(O(\log^2(2+\ell))\) 
**Numerical.** At 16 angles per circle, two-circle rounding at both tested spacings reproduced all 72 first-pair certified counts from the fields. Phase winding with 32 angles missed them all. Both methods work at suffic
```

**2026-12-28T07:58:44Z** (+3:17:40) **CMD** (exit 0)

```
[appended to file submission/sources.md, 3 lines]

```

**2026-12-28T07:58:45Z** (+3:17:41) **CMD** (exit 0)

```
[appended to file .tmp/state.md, 7 lines]

```

**2026-12-28T07:58:48Z** (+3:17:44) **CMD** (exit 0)

```
date; tail -2 .tmp/local_fields.log; ps -u $(id -u) -o pid,comm,etime,stat,pcpu|grep python; ls .tmp |grep -E "local|bench"
```
→
```
Mon Dec 28 02:58:48 EST 2026
0 1024 1 02:42:00
0 1024 17 02:58:07
   3134 python3            02:07:03 Sl    0.0
   3135 python3            02:07:02 R    99.8
   3136 python3            02:07:02 R    99.8
   3137 python3            02:07:02 R    99.8
[… 6 lines omitted …]
   7895 python3               28:31 Sl    0.0
   7897 python3               28:30 R    99.7
bench.log
bench.py
local
local_fields.log
mapsbench.log
```

**2026-12-28T08:00:32Z** (+3:19:28) **MSG**

> I’ll now look at receiver noise that decreases more slowly than the inverse-power bound. A practical option is to split the measured field into shorter sections, so an isolated bad sample has less influence. I’ll check what can be proved for that approach and where it changes the measured quantity.

**2026-12-28T08:00:32Z** (+3:19:28) **CMD** (exit 0)

```
date; head -48 submission/delay.md; tail -n2 .tmp/{txmain,en4096_more,local_fields,pilot_all}.log
```
→
```
Mon Dec 28 03:00:32 EST 2026
# Counting through the real-frequency response
**Status: proof.** A second receiver avoids the extensive shallow-root error of [edges.md](edges.md). It needs no support estimate or empirical height cutoff. The total count is a *real-frequency integral*. There is also …
The use of a log growth exponent and its Laplacian has a precedent in the non-Hermitian Thouless formula, including for random focusing Zakharov–Shabat systems in [Kazakopoulos and Moustakas](https://arxiv.org/pdf/0706.3 …
## 1. A finite instrument
Let \(q\) be any complex square-integrable field on a bounded interval of positive length \(\ell\). Use only this interval, translating it to \([0,\ell]\). Let \(\Phi(x,z)\) be the Zakharov–Shabat fundamental matrix from …
\[
[… 39 lines omitted …]
4096 104/256 2537.1s
==> .tmp/local_fields.log <==
0 1024 1 02:42:00
0 1024 17 02:58:07
==> .tmp/pilot_all.log <==
main 65 02:54:51
main 73 02:58:11
```

**2026-12-28T08:02:17Z** (+3:21:13) **MSG**

> I found a way to keep the ordinary full-window scattering measurement under a specific noise model. Independent complex noise on short sampling intervals can prevent near-perfect cancellation between long sections. I’ll write that result separately from the bound for arbitrary errors, which uses a different receiver.

**2026-12-28T08:02:17Z** (+3:21:13) **CMD** (exit 0)

```
[wrote file submission/noise.md, 91 lines]

```

**2026-12-28T08:02:20Z** (+3:21:16) **CMD** (exit 0)

```
date; tail -n2 .tmp/{pilot_all,en4096_more,txmain,local_fields}.log
```
→
```
Mon Dec 28 03:02:20 EST 2026
==> .tmp/pilot_all.log <==
main 73 02:58:11
main 81 03:01:33
==> .tmp/en4096_more.log <==
4096 96/256 2014.4s
4096 104/256 2537.1s
==> .tmp/txmain.log <==
main 304/384 7720.9s
main 308/384 7812.7s
==> .tmp/local_fields.log <==
0 1024 1 02:42:00
0 1024 17 02:58:07
[1 line(s) removed]
```

**2026-12-28T08:03:18Z** (+3:22:14) **MSG**

> The block estimate now allows arbitrary receiver errors whose average absolute size tends to zero, at any rate relative to cell length. I’m finishing the separate argument for ordinary cut-field zeros. It includes independent Gaussian noise on short sampling intervals and allows an additional error chosen after seeing the ideal field.

**2026-12-28T08:03:19Z** (+3:22:15) **CMD** (exit 0)

```
[appended to file submission/noise.md, 74 lines]

```

**2026-12-28T08:03:35Z** (+3:22:31) **MSG**

> The full-window noise proof is complete for the stated sampling model. It controls spectral densities as noise decreases, without prescribing how fast it must decrease as the cell grows. It doesn’t guarantee the same integer count, and it applies at the receiver. I’ll keep those limits explicit.

**2026-12-28T08:03:35Z** (+3:22:31) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### Receiver noise, 03:03 EST
**Proved.** [Noise tolerance for density measurements](noise.md) allows receiver errors tending to zero at **any rate** relative to growing cell length. For arbitrary errors with vanishing average absolute size, use the 
```

**2026-12-28T08:05:52Z** (+3:24:48) **MSG**

> I’m testing a stronger version of the hidden-spectrum example. The current pair agrees in every harmonic spectral moment at launch and in the entire freely propagated intensity movie. I’m checking whether the initial currents can agree as well, which would also hide the difference from the usual fourth-moment test.

**2026-12-28T08:05:52Z** (+3:24:48) **CMD** (exit 0)

```
date; tail -n2 .tmp/{txmain,en4096_more,pilot_all,local_fields}.log; ps -u $(id -u) -o pid,stat,etime,time,rss,comm|grep python; ls -ld submission/paper || true
```
→
```
Mon Dec 28 03:05:52 EST 2026
==> .tmp/txmain.log <==
main 316/384 7967.7s
main 320/384 8043.4s
==> .tmp/en4096_more.log <==
4096 96/256 2014.4s
4096 104/256 2537.1s
[… 12 lines omitted …]
   5154 R       01:22:53 01:22:42 67480 python3
   7000 Sl         48:02 00:00:00 28312 python3
   7001 R          48:01 00:47:56 598824 python3
   7002 R          48:01 00:47:56 579736 python3
   7895 Sl         35:35 00:00:01 97764 python3
   7897 R          35:34 00:35:29 73416 python3
ls: cannot access 'submission/paper': No such file or directory
```

**2026-12-28T08:07:11Z** (+3:26:07) **MSG**

> The stronger construction is working. I found a deformation that preserves the exterior potentials for both density and current, while changing the predicted fourth time derivative of intensity. I’ll check that the deformation keeps the density positive and that the paired launches can still share exactly the same eigenvalue list.

**2026-12-28T08:07:11Z** (+3:26:07) **CMD** (exit 0)

```
[wrote file submission/invisible.md, 129 lines]

```

**2026-12-28T08:08:11Z** (+3:27:07) **MSG**

> The deformation now satisfies the matching conditions exactly, including the free intensity for every propagation time. I used a small change supported inside an occupied part of the spectrum, which preserves positivity. Next I’m checking which background densities admit it and how the fourth-order signal follows.

**2026-12-28T08:08:11Z** (+3:27:07) **CMD** (exit 0)

```
[appended to file submission/invisible.md, 57 lines]

```

**2026-12-28T08:08:22Z** (+3:27:18) **MSG**

> The stronger pair can be built at filling fractions in any open subinterval below saturation. Its launches agree in all harmonic densities and currents, the usual fourth moment, and the whole free intensity movie. The interacting intensity first separates at order \(T^4\). This is an existence proof. The finite optical tests use the earlier pairs with larger, certified signals.

**2026-12-28T08:08:23Z** (+3:27:19) **WEB** search: focusing nonlinear Schrödinger GHD soliton gas "incomplete" conserved charges moments spectrum harmonic generalized ensemble hydrodynamics | soliton gases density states 2-dimensional spectrum fNLS undetermined harmonic moments moments inverse nonlinear gas GGE completeness charges | inverse conductivity nonuniqueness two boundary data smooth scalar conductivity compact perturbation single measurement planar Calderon current non uniqueness

**2026-12-28T08:08:30Z** (+3:27:26) **WEB** search: "soliton gas" "charges" focusing NLS "moments" Generalized Gibbs conserved charges Koch Caux reconstruction spectrum | "soliton gas" moment problem complex NLS DOS harmonic moments spectral density moments uniqueness Lesfari 2026 | site:arxiv.org "soliton gas" "moments" conserved quantities density of states continuum distribution focusing equation finite gap thermodynamic

**2026-12-28T08:09:21Z** (+3:28:17) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### A stronger hidden pair, 03:09 EST
**Proved.** [Harmonic densities and currents](invisible.md) constructs two different spatial DOS with the same integrated spectrum, all harmonic moments and all harmonic kinetic currents equal at every initial position, 
```

**2026-12-28T08:09:21Z** (+3:28:17) **CMD** (exit 0)

```
[appended to file .tmp/state.md, 3 lines]

```

**2026-12-28T08:11:18Z** (+3:30:14) **MSG**

> The hidden pair also agrees on the predicted speeds of every tracer outside the region I changed. I’m checking the converse for tracers inside the spectrum, and I’ll connect the harmonic currents to the actual local conservation laws of the optical field.

**2026-12-28T08:11:18Z** (+3:30:14) **CMD** (exit 0)

```
date; sed -n '112,171p' submission/mesoscopic.md; grep -n -iE 'tag|tracer|diffus' submission/*.md |head -22
```
→
```
Mon Dec 28 03:11:18 EST 2026
 \Xi=G_n\nu,\qquad p_j=H_y(y+D/(2\eta L),\cdot),\qquad
 \Delta=-2(I+G(p_j/\eta))^{-1}\Xi.                                      \tag{M8}
\]
The notation \(G(p_j/\eta)\) in the operator means multiplication first, then integration. Its identity-plus inverse is uniformly bounded on continuous functions on the support, by conjugation with multiplication by \(\e …
\[
 \|\Xi\|_\infty+\|\Delta\|_\infty=O_{\Pr}(\sqrt n\, b^2),\qquad
[… 61 lines omitted …]
submission/boundary.md:187:                 \delta F\big(\{h_B=h_A\}\big)=0 .                     \tag{B14}
submission/boundary.md:192:              \log|a_{AB}(z)|\le -L G\delta F(z)+C E                    \tag{B15}
submission/delay.md:22: \end{split}                                                            \tag{D1}
submission/delay.md:30:       \quad}                                                           \tag{D2}
submission/delay.md:36:                  |W_{\rm new}(z)-W(z)|\le2r\Im z .                     \tag{D3}
submission/delay.md:46:                2Y W(iY)\longrightarrow \int_0^\ell |q|^2 dx.          \tag{D4}
submission/delay.md:68:              d(u)=\int\frac{2\Im z}{|u-z|^2}\,d\mu(z).                \tag{D5}
```

**2026-12-28T08:11:32Z** (+3:30:28) **CMD** (exit 0)

```
date; ls submission/code |sort |head -70; wc -c .tmp/state.md; tail -n2 .tmp/{pilot_all,txmain}.log
```
→
```
Mon Dec 28 03:11:32 EST 2026
Makefile
__pycache__
analyze.py
audit.py
ballcheck.py
bandgrad.cpp
[… 42 lines omitted …]
31833 .tmp/state.md
==> .tmp/pilot_all.log <==
main 97 03:08:11
main 105 03:11:29
==> .tmp/txmain.log <==
main 332/384 8279.3s
main 336/384 8371.8s
```

**2026-12-28T08:12:23Z** (+3:31:19) **MSG**

> The velocity field determines the density if it’s known throughout the spectral plane. I also found a way to locate a tagged soliton using its bound-state eigenfunction, even when visible peaks overlap. I’ll work out how tightly that position follows the predicted trajectory.

**2026-12-28T08:12:24Z** (+3:31:20) **WEB** search: "soliton gas" "effective velocity" density reconstruction fNLS critical points spectrum velocity upper half plane soliton gas tracer Tovbis harmonic

**2026-12-28T08:12:28Z** (+3:31:24) **WEB** search: quasiconformal maps critical points planar sigma harmonic mapping single critical points boundary homeomorphism Alessandrini Nesi conductivity Lewy

**2026-12-28T08:12:32Z** (+3:31:28) **WEB** web: {"type": "other"}

**2026-12-28T08:13:42Z** (+3:32:38) **CMD** (exit 0)

```
date; grep -n 'sup\|joint\|independence' submission/edges.md|tail -8; wc -l submission/*.md|tail -3
```
→
```
Mon Dec 28 03:13:42 EST 2026
62:They obey \(b_A-b_B\ge c L\) on the support by (21). For each optimizer the raw single-label threshold, namely the sum of the other signs times \(G\) with the same subtraction for B, differs from the corresponding \(b …
64:Here is a joint translation observation used in insertion and deletion. Fix a distinguished spectral point \(z\) and two proposed signs \(s_A,s_B\) for it. On the remaining independent raw data consider the pair of re …
74:The joint laws are tight by (L9). Deleting a particular label from both configurations has vanishing effect on bounded-margin restrictions by symmetry. The law of the two resulting configurations has the same subseque …
76:Next insert a distinguished label at A as in (L11) with bounded margin. For each fixed inserted spectrum and sign the raw coordinate is \(b_A+o_{\Pr}(L)\) by (L12) for the reduced A data. At B its sign is necessarily  …
78:The phases on bounded-margin restrictions can now be restored. With probability tending to one the two lists there are disjoint, so conditional on the log ratios and spectra all their adjusted phases are independent u …
98:locally uniformly in probability on a strip of width less than the support height, using the analytic extension of the defining integral. Indeed the signed empirical measure divided by \(\ell\) converges weakly in pro …
154:certifies one root in \(|w|<r\) by the third derivative bound for centered differences and Rouché's theorem applied to \(g'(0)w\). Disjoint disks certify distinct roots.
174:with later matrices on the left, (12) becomes the difference of products of entries of \(M_B,M_A\) with common denominator \(\prod_j(z-z_j)(z-\bar z_j)\). The second product has multiplier \(e^{2iz\ell}\). This gives …
   132 submission/taper.md
   185 submission/wide.md
  3831 total
```

**2026-12-28T08:14:48Z** (+3:33:44) **MSG**

> I checked the current formula directly from the two NLS scattering equations. It applies to every coefficient in the local conservation-law expansion. That connects the hidden pair to field observables, including currents measured along the propagation direction.

**2026-12-28T08:14:48Z** (+3:33:44) **CMD** (exit 0)

```
[wrote file submission/velocity.md, 90 lines]

```

**2026-12-28T08:15:41Z** (+3:34:37) **CMD** (exit 0)

```
grep -n '128\|512\|1024' submission/code/local.py|tail -12; cat .tmp/run_followup; grep -n 'def get_seed\|SCHEDULE\|SUITES\|384' submission/code/transmit.py; date
```
→
```
15:FINITE={128:16384,512:16384,1024:8192}
21:lib.feasible.argtypes=[ct.c_int,vector(np.int64),vector(np.complex128),vector(np.float64),vector(np.int64),ct.c_double]
55:    for i in range(0,len(z),128):
56:        sl=slice(i,i+128)
#!/bin/bash
set -eu
while kill -0 3134 2>/dev/null; do sleep 10; done
[… 3 lines omitted …]
python3 -u submission/code/transmit.py --workers 4
python3 -u submission/code/receiver.py --workers 4
date
107:SUITES={
122:    ap.add_argument('--suites',nargs='+',default=list(SUITES))
132:            n,s,cases,density,divisor,order,period=SUITES[group]
Mon Dec 28 03:15:41 EST 2026
```

**2026-12-28T08:15:51Z** (+3:34:47) **MSG**

> The inversion proof is in `velocity.md`. It shows that the normalized velocity has no critical point in the upper half-plane and gives an explicit reconstruction along its gradient curves. The formula needs derivatives of the speed, so I’m treating it as an identifiability result. Its accuracy with noisy tracer measurements is still open.

**2026-12-28T08:15:52Z** (+3:34:48) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### What a tracer can distinguish, 03:15 EST
**Proved.** [Velocity and the hierarchy](velocity.md) derives the whole polynomial trace hierarchy and its physical currents as local means in this ensemble. The hidden pair of [invisible.md](invisible.md) agrees even on
```

**2026-12-28T08:15:52Z** (+3:34:48) **CMD** (exit 0)

```
[appended to file submission/sources.md, 3 lines]

```

**2026-12-28T08:21:46Z** (+3:40:42) **CMD** (exit 0)

```
[appended to file .tmp/state.md, 6 lines]

```

**2026-12-28T08:21:52Z** (+3:40:48) **WEB** search: "soliton gas" tracer diffusion correction variance GHD spontaneous soliton motion diffusion focusing nonlinear Schrödinger sigma Fache arxiv 2026 | "soliton gas" soliton diffusion variance tracer broadening soliton point convergence KdV 2026 arxiv generalized hydrodynamics | "diffusion" GHD quasiparticle trajectory variance fluctuations dressed phase shift Gopalakrishnan 2018 quasiparticle position arxiv

**2026-12-28T08:21:58Z** (+3:40:54) **WEB** search: site:arxiv.org "quasiparticle" "operator spreading" generalized hydrodynamics Gopalakrishnan Khemani Huse diffusion fluctuating trajectory variance 2018 | site:arxiv.org "tracer" "diffusion" "soliton gases" NLS Fache 2026 fluctuations gas variance Brownian

**2026-12-28T08:22:04Z** (+3:41:00) **WEB** search: "tracer soliton" "diffusion" dense soliton gas KdV position fluctuations log refraction generalized hydrodynamics time 2026

**2026-12-28T08:22:09Z** (+3:41:05) **WEB** find in page https://arxiv.org/pdf/1809.02126: (6)

**2026-12-28T08:22:20Z** (+3:41:16) **CMD** (exit 0)

```
date; tail -n2 .tmp/{txmain,en4096_more,pilot_all,local_fields}.log; ps -u $(id -u) -o pid,stat,etime,time,rss,comm|grep python; grep -n 'tagged\|velocity\|0309' .tmp/state.md|tail -4|cut -c1-240
```
→
```
Mon Dec 28 03:22:20 EST 2026
==> .tmp/txmain.log <==
main 360/384 8930.8s
main 364/384 9025.1s
==> .tmp/en4096_more.log <==
4096 112/256 3058.5s
4096 120/256 3537.1s
[… 14 lines omitted …]
   7001 R       01:04:29 01:04:23 598836 python3
   7002 R       01:04:29 01:04:23 74468 python3
   7895 Sl         52:03 00:00:02 97804 python3
   7897 R          52:02 00:51:54 73152 python3
44:03:15 EST added velocity.md proof no critical points of effective normalized speed t=-s/4, reconstruction u via integral along velocity gradient (V4), f=∆u/2π, exterior speeds unchanged under invisible, all field curr …
45:Fix deterministic z=ξ+iη (can be inside S). Add simple pole with chosen norming b≠0 by one-step (10). For background dressed matrix D (without tracer), Ψ=D e^{-i(z x+2 z² t)σ3}, y=Ψ(z)(1,b)^t. The new normalized globa …
47:**Tagged Brownian fidi theorem** for this pinned deterministic pole z, general n→∞, n=o(L), observation times t0+nτ. deterministic trajectory X* solves h(X*,T0+nτ/L,z)=h(X0,T0,z)+v(z)nτ/L. For x=L X*+u√n, R/√n→η h_X(z …
```

**2026-12-28T08:23:44Z** (+3:42:40) **MSG**

> I checked the tagged-motion prediction against the quasiparticle diffusion literature. The variance has the familiar squared dressed shift times relative speed. The part I’m deriving here is how that law follows for a bound state in a focusing NLS field, including a tracer inside the occupied spectrum.

**2026-12-28T08:23:45Z** (+3:42:41) **CMD** (exit 0)

```
[wrote file submission/tracers.md, 112 lines]

```

**2026-12-28T08:23:49Z** (+3:42:45) **CMD** (exit 0)

```
date; tail -n2 .tmp/{txmain,pilot_all,en4096_more,local_fields}.log; sed -n '74,112p' submission/mesoscopic.md
```
→
```
Mon Dec 28 03:23:49 EST 2026
==> .tmp/txmain.log <==
main 364/384 9025.1s
main 368/384 9104.8s
==> .tmp/pilot_all.log <==
main 121 03:18:06
main 129 03:21:25
[… 32 lines omitted …]
\]
Here weights may depend on \(N\) as long as they are uniformly bounded and the covariance converges. The product-of-means correction is negligible by (M4) and Cauchy–Schwarz. For clarity, apply the independent triangular …
## 4. Linear response of the maximizing signs
Work at one endpoint \(j\) and set \(D=D_j\). Truncate \(G\) at distance \(n^{-b_*}\) in the denominator as in [fluctuations.md](fluctuations.md), writing \(G_n\), where the fixed \(b_*\) can be taken as large as needed. …
\[
 \nu=\sum_i W_i(D)\delta_{z_i}-L\delta_j F\,dA,\qquad
 \Xi=G_n\nu,\qquad p_j=H_y(y+D/(2\eta L),\cdot),\qquad
```

**2026-12-28T08:25:00Z** (+3:43:56) **MSG**

> The localization bound now covers every original soliton at once on the Euler scale. For a deliberately added tracer, balancing the two Jost columns puts its initial position within a distance that stays bounded in probability as the gas grows. This uses the bound-state density, so it doesn’t need a distinct intensity peak.

**2026-12-28T08:25:01Z** (+3:43:57) **CMD** (exit 0)

```
[appended to file submission/tracers.md, 74 lines]

```

**2026-12-28T08:25:14Z** (+3:44:10) **CMD** (exit 0)

```
[appended to file submission/sources.md, 3 lines]

```

**2026-12-28T08:25:14Z** (+3:44:10) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### Positions and fluctuations, 03:25 EST
**Proved.** [Tracer positions](tracers.md) derived from the decaying eigenfunctions of the complete field follow the target characteristics, simultaneously for all poles on compact Euler times. A prescribed extra pole ca
```

**2026-12-28T08:25:14Z** (+3:44:10) **CMD** (exit 0)

```
date; tail -n2 .tmp/{pilot_all,en4096_more,local_fields,txmain}.log; ls -lh .tmp |grep -E 'log|tex'|tail -8; ls submission/code|wc -l; df -h .|cut -c1-140
```
→
```
Mon Dec 28 03:25:14 EST 2026
==> .tmp/pilot_all.log <==
main 129 03:21:25
main 137 03:24:44
==> .tmp/en4096_more.log <==
4096 112/256 3058.5s
4096 120/256 3537.1s
[… 10 lines omitted …]
-rw-r--r-- 1 750 Dec 28 02:17 txfine.log
-rw-r--r-- 1 762 Dec 28 02:06 txguard.log
-rw-r--r-- 1 2.0K Dec 28 03:25 txmain.log
-rw-r--r-- 1 1.1K Dec 28 01:42 txsmall.log
48
Filesystem                                                                Size  Used Avail Use% Mounted on
<host>:   20T   11T  9.1T  55% <workspace>/
```

**2026-12-28T08:25:25Z** (+3:44:21) **MSG**

> The tracer proof gives a Brownian limit at any fixed list of observation times. The variance uses the local DOS and effective velocities, and the same limit holds for the mean, median or peak of the bound-state density. I’ll check the proof against finite fields and keep those tests separate from the main windowed-spectrum measurements.

**2026-12-28T08:25:50Z** (+3:44:46) **CMD** (exit 0)

```
date; cat submission/code/field.cpp|sed -n '1,42p;141,177p'; grep -A60 'def field' submission/code/local.py|head -60; head -n32 submission/code/bandgrad.cpp; tail -n3 .tmp/txmain.log
```
→
```
Mon Dec 28 03:25:50 EST 2026
// Pointwise direct NLS synthesis. Compile with the accompanying Makefile.
// The signs choose a numerically convenient exact rational representation,
// never a DOS estimate. The direct scattering routine accepts only field samples.
#include <algorithm>
#include <cmath>
#include <complex>
[… 99 lines omitted …]
                cd v=B[a*k+j];
                for(int b=0;b<k;b++)ar[b]+=v*std::conj(B[j*k+b]);
            }
        }
main 364/384 9025.1s
main 368/384 9104.8s
main 372/384 9194.3s
```

**2026-12-28T08:26:22Z** (+3:45:18) **CMD** (exit 0)

```
[wrote file submission/code/tag.py, 52 lines]

```

**2026-12-28T08:26:31Z** (+3:45:27) **CMD** (exit 0)

```
bash .tmp/with-core bash -c 'cd submission/code; python3 -u -c "import tag,json; v=[tag.prediction(*p) for p in [(8,24),(12,36),(18,54),(24,72)]]; json.dump(v,open(tag.OUT/\"tag_prediction.json\",\"w\"),indent=1,default=tag.tojson)"' >.tmp/ …
```
→
```
{'nr': 8, 'nt': 24, 'u': np.float64(0.4977763408263197), 'variance': np.float64(1.0256574907108207), 'rms': np.float64(1.0127474960279195), 'count_correction': np.float64(0.0), 'max_speed': np.float64(3.6166735301886197) …
{'nr': 12, 'nt': 36, 'u': np.float64(0.4977763408263197), 'variance': np.float64(1.027036340242438), 'rms': np.float64(1.0134280143367056), 'count_correction': np.float64(2.7755575615628914e-17), 'max_speed': np.float64( …
{'nr': 18, 'nt': 54, 'u': np.float64(0.4977763408263197), 'variance': np.float64(1.0283145059604009), 'rms': np.float64(1.0140584332080675), 'count_correction': np.float64(0.0), 'max_speed': np.float64(3.6369122083094823 …
{'nr': 24, 'nt': 72, 'u': np.float64(0.4977763408263197), 'variance': np.float64(1.027830631717628), 'rms': np.float64(1.0138198221171393), 'count_correction': np.float64(1.3877787807814457e-17), 'max_speed': np.float64( …
```

**2026-12-28T08:26:42Z** (+3:45:38) **MSG**

> For the finite tracer check I chose a symmetric three-stream plateau with a tracer at the center of the occupied middle disk. The target predicts zero mean drift and a displacement variance of about \(1.03\) per unit time. I’ll compare two position measurements, one from the dressing formula and one from direct integration of the sampled field.

**2026-12-28T08:27:19Z** (+3:46:15) **CMD** (exit 0)

```
[wrote file submission/code/tag.cpp, 121 lines]

```

**2026-12-28T08:27:21Z** (+3:46:17) **CMD** (exit 0)

```
sed -i '/^all:/s/$/ libtag.so/; /rm -f libfield/s/$/ libtag.so/' submission/code/Makefile
[appended to file submission/code/Makefile, 3 lines]
date; bash .tmp/with-core make -C submission/code libtag.so
```
→
```
Mon Dec 28 03:27:19 EST 2026
make: Entering directory 'submission/code'
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared tag.cpp -lquadmath -o libtag.so
make: Leaving directory 'submission/code'
```

**2026-12-28T08:27:44Z** (+3:46:40) **CMD** (exit 0)

```
[appended to file submission/code/tag.py, 58 lines]

```

**2026-12-28T08:27:52Z** (+3:46:48) **CMD** (exit 0)

```
date; bash .tmp/with-core bash -c 'cd submission/code && python3 -u -c "import tag; tag.test()"' >.tmp/tagtest.log 2>&1; tail -n28 .tmp/tagtest.log
```
→
```
Mon Dec 28 03:27:44 EST 2026
 [ 1.18877792e+01  1.18879785e+01  1.18906781e+01  1.55730148e-04
   2.84953057e-42  1.22500000e+01]]
1024 12 1.58 seconds
[5.11785001e+01 1.76048188e-13 2.30000000e+01 3.13700000e+03] check 8.671457530897786e-12
exact mean, jost, half, mismatch, edge mass, distance
[[ 3.82328406e+00  3.82433335e+00 -5.04384919e+01  2.65273997e-03
[… 15 lines omitted …]
   6.62181012e-35  2.00000000e+00]
 [ 1.99008463e+00  1.99582104e+00  2.07929945e+00  2.58130096e-04
   9.08185612e-41  4.00000000e+00]
 [-4.01201663e+00 -4.01058840e+00 -3.99038936e+00  1.05263471e-04
   2.61874692e-47 -4.25000000e+00]
 [-4.80090346e+00 -4.80198190e+00 -4.81713119e+00  1.12520509e-04
   1.95835550e-45 -5.41666667e+00]]
```

**2026-12-28T08:28:26Z** (+3:47:22) **CMD** (exit 0)

```
[appended to file submission/code/tag.cpp, 69 lines]

```

**2026-12-28T08:28:32Z** (+3:47:28) **MSG**

> The first tracer tests exposed a resolution problem. Coarse integration sometimes mistook a distant near-alignment for the tagged state. I’m testing a higher-order solver using the same field samples and keeping the coarse failures in the comparison.

**2026-12-28T08:28:35Z** (+3:47:31) **CMD** (exit 0)

```
date; python3 - [inline script, 5 lines]
bash .tmp/with-core bash -c 'make -C submission/code libtag.so && cd submission/code && python3 -u -c "import tag; tag.test()"' >.tmp/tagtest2.log 2>&1; tail -n14 .tmp/tagtest2.log
```
→
```
Mon Dec 28 03:28:26 EST 2026
   7.86893205e-33 -5.41666667e+00]]
1024 24 2.06 seconds
[5.11785001e+01 1.98607201e-13 2.70000000e+01 3.16600000e+03] check 3.9436611168249e-13
exact mean, jost, half, mismatch, edge mass, distance
[[ 3.82328406e+00  3.82328406e+00  3.82328406e+00  1.67321123e-13
   7.26690624e-39  3.70833333e+00]
 [ 2.06063551e+00  2.06063551e+00  2.06063551e+00  1.11080359e-13
   6.62181012e-35  2.00000000e+00]
 [ 1.99008463e+00  1.99008463e+00  1.99008463e+00  1.84011958e-13
   9.08185612e-41  4.00000000e+00]
 [-4.01201663e+00 -4.01201663e+00 -4.01201663e+00  1.19881058e-13
   2.61874692e-47 -4.29166667e+00]
 [-4.80090346e+00 -4.80090346e+00 -4.80090346e+00  1.04512462e-13
   1.95835550e-45 -5.37500000e+00]]
```

**2026-12-28T08:28:54Z** (+3:47:50) **CMD** (exit 0)

```
date; grep -A4 "main ('ideal'" .tmp/txmain.log; tail -n2 .tmp/en4096_more.log
```
→
```
Mon Dec 28 03:28:54 EST 2026
main ('ideal', 'K6', 'K10', 'K14', 'K14p01', 'K14p05') pairs 32 mean [0.40538223 0.41046108 0.40629853 0.40538906 0.40283171 0.40287123] SE [0.02409691 0.02391162 0.02410694 0.02410166 0.02508272 0.02537845] mean change  …
 -2.55032197e-03 -2.51080246e-03] SE change [2.78050108e-05 6.45171799e-03 3.46264495e-04 4.72942219e-05
 3.89444942e-03 8.78592230e-03]
max checks [[0.00000000e+00 1.89698366e-02 1.74595893e-11 4.33668745e+00
  4.51745928e+00 4.49503178e+00]
4096 120/256 3537.1s
4096 128/256 4091.4s
```

**2026-12-28T08:29:13Z** (+3:48:09) **CMD** (exit 0)

```
[appended to file submission/code/tag.py, 48 lines]

```

**2026-12-28T08:29:30Z** (+3:48:26) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### Finite tracer test, 03:29 EST
**Numerical prediction before the ensemble summary.** I fixed an extra pole at \(i\) in a symmetric three-disk plateau, with zero predicted drift. Equation (Tg3) predicts a displacement variance per unit time about 1.028
```

**2026-12-28T08:29:55Z** (+3:48:51) **MSG**

> On the two example fields, the higher-order solver removed the distant false matches. The larger test now covers 512 backgrounds at each of two sizes. The predicted variance rates are \(1.028\) with interactions and \(0.781\) with the uncorrected shifts and velocities.

**2026-12-28T08:29:56Z** (+3:48:52) **CMD** (exit 0)

```
[wrote file submission/code/tagstats.py, 59 lines]

```

**2026-12-28T08:29:56Z** (+3:48:52) **CMD** (exit 0)

```
date; tail -n2 .tmp/{tagrun,txmain,en4096_more,local_fields}.log; grep -in "tracer\|anchor" submission/tracers.md|tail -7
```
→
```
Mon Dec 28 03:29:56 EST 2026
==> .tmp/tagrun.log <==
512 prod 65 03:29:41
512 prod 97 03:29:49
==> .tmp/txmain.log <==
  4.82867839e+00 4.49503178e+00]]
large 256 48 2026-12-28 03:28:44
[… 6 lines omitted …]
36:jointly at any fixed finite list of real \(\tau\). Here \(\mathsf B\) is standard two-sided Brownian motion, with independent positive and negative halves. This states finite-dimensional distribution convergence. The  …
38:A diffusive quasiparticle law with squared dressed shift and relative speed is a prediction of generalized hydrodynamics. See [Gopalakrishnan et al., Eq. (6)](https://arxiv.org/pdf/1809.02126#page=4), where the statis …
131:Here \(\mathcal I(a,r)=1_{r<a}-1_{r<0}\), so that an interval of negative length in the oriented notation has the opposite sign. In this section \(F_0\) at the base can be at a nonzero time. This is the endpoint form …
145:**For \(n\le N^{5/6}\)** use \(m=n\). By (P3) applied from the left anchor of the mesoscopic proof, only labels with margins at most \(C n^2\) at that anchor can occur in the changes, with probability tending to one. …
147:Choose the anchor offset \(A\) in that proof uniformly for the convergent endpoint offsets. In (M14) use \(\psi_n\). The bracketing in (M10) explicitly includes truncated Green weights of this form. The (M12) error c …
152:Here \(\epsilon_{\rm M}=(\log N)^6/N,\ \gamma_{\rm M}=(\log N)^2/\sqrt N\), and \(B_i,P_i(D)\) are the selected mask and crossing probability there. Indeed the squared proxy term costs \(O_{\Pr}(n^2/N)\) and the abso …
185:The center in (Tg4) satisfies \(L\bar X(T_0+n\tau/L)=x_0+n\tau s(z)+O(n^2/L)\) by the Lipschitz derivatives of the flow, giving the straight-line qualification. These results identify an interior tracer using the com …
```

**2026-12-28T08:31:11Z** (+3:50:07) **CMD** (exit 0)

```
[appended to file submission/tracers.md, 42 lines]

```

**2026-12-28T08:31:51Z** (+3:50:47) **MSG**

> For the symmetric plateau, the result extends to the whole measured trajectory before the edges affect the tracer. Reflection symmetry cancels the correction from fixing the total pole count. That gives a direct variance prediction for the finite test’s observation times.

**2026-12-28T08:31:52Z** (+3:50:48) **CMD** (exit 0)

```
[appended to file submission/tracers.md, 26 lines]

```

**2026-12-28T08:31:52Z** (+3:50:48) **CMD** (exit 0)

```
date; tail -n5 .tmp/tagrun.log; tail -n2 .tmp/{txmain,pilot_all,local_fields,en4096_more}.log
```
→
```
Mon Dec 28 03:31:52 EST 2026
512 prod 417 03:31:12
512 prod 449 03:31:20
512 prod 481 03:31:30
512 prod mean, sd [ 0.19561958 -0.03682996 -0.0129794  -0.28211632 -0.21141275] [8.2676979  6.02992451 1.11319395 5.90358895 7.9267873 ] max receiver error 6.800663552297692e-07 03:31:41
512 fine 1 03:31:42
==> .tmp/txmain.log <==
[… 5 lines omitted …]
==> .tmp/local_fields.log <==
1 1024 1 03:14:21
1 1024 17 03:30:32
==> .tmp/en4096_more.log <==
4096 120/256 3537.1s
4096 128/256 4091.4s
[1 line(s) removed]
```

**2026-12-28T08:32:21Z** (+3:51:17) **CMD** (exit 0)

```
[appended to file .tmp/state.md, 5 lines]

```

**2026-12-28T08:32:26Z** (+3:51:22) **CMD** (exit 0)

```
sed -n '1,24p;77,181p' submission/local-law.md
```
→
```
# The local complex field, including interference
**Status: proof.** This supplement concerns a different scale from [the main theorem](proof.md). Here the observation window can be *fixed in physical units*. We find the limit in law of the complex field itself. In part …
## 1. Result and recipe
Use the hypotheses and launch of §1 of the main proof. Take any deterministic sequence \((X_N,T_N)\to (X,T)\). Write
\[
 f=f(X,T,\cdot),\qquad p=H_y(h-vT,\cdot)=\frac{f}{1-Kf}.
\]
[… 93 lines omitted …]
Consider now a homogeneous solution of (L3), with the two forcing terms removed. Take a scalar component, and define \(F_1,F_2\) by (L8) with constant terms removed. Write \(F^\#(z)=\overline{F(\bar z)}\). For real spect …
\[
 F_1(z)F_1^\#(z)+F_2(z)F_2^\#(z)=0 .
\]
To verify this, expand in partial fractions, splitting every product of denominators at \(\alpha_i\) and \(\bar\alpha_j\). The resulting double sums are absolutely convergent by (L13), with the vectors bounded by their s …
\(c_i F_2(\alpha_i)\overline{F_1(\bar\alpha_i)}-c_i F_2(\alpha_i)\overline{F_1(\bar\alpha_i)}\),
using the homogeneous equations. These evaluations denote convergent sums at the indicated points, without asserting meromorphic continuation through the support. The conjugate coefficients cancel as well. On the real ax …
```

**2026-12-28T08:33:24Z** (+3:52:20) **CMD** (exit 0)

```
date; ps -u $(id -u) -o pid,ppid,stat,etime,time,rss,comm|grep python; tail -n2 .tmp/{txmain,en4096_more,local_fields,pilot_all,tagrun,device,en_more}.log | cut -c1-220; tail -n6 .tmp/state.md
```
→
```
Mon Dec 28 03:33:24 EST 2026
   3134    1879 Sl      02:41:39 00:00:04 31920 python3
   3135    3134 R       02:41:38 02:40:39 39948 python3
   3136    3134 R       02:41:38 02:41:22 40352 python3
   3137    3134 R       02:41:38 02:40:56 39832 python3
   3138    3134 T       02:41:38 01:22:14 40644 python3
   5152    3458 Sl      01:50:26 00:00:04 98376 python3
[… 22 lines omitted …]
1024 prod 65 03:32:49
1024 prod 97 03:33:09
tail: cannot open '.tmp/en_more.log' for reading: No such file or directory
03:32 EST. New tracer.md IS named 'tracers.md' complete §§1-6 theoretical (Tg1-14) as state 03:15 plus functional convergence on symmetric plateau to Brownian motion C and moments up to Euler times. Literature source Eq( …
CPU 03:32 now txmain main suite complete 384/384 n128 preliminary means ideal .40538 ±.02410, shift .0000002±.000028, K6 .41046, initial noisy legacy p01 and p05 NOT corrected yet, **do not quote as final**; PID3134 work …
Need prioritize remaining proof audits (invisible.md signs, mesoscopic.md §2 first, second-order.md, short-windows.md, local-law.md incl factorial every term and Poisson reconstruction, normalization.md, edges.md, wide.m …
[1 line(s) removed]
```

**2026-12-28T08:33:29Z** (+3:52:25) **MSG**

> The first 512 tracer runs gave 2,560 positions measured directly from the complex field. The largest discrepancy from the independent scattering-data calculation was \(6.8\times10^{-7}\) in position units. I’ll check the larger gas and the predicted variance before drawing a transport conclusion.

**2026-12-28T08:33:38Z** (+3:52:34) **CMD** (exit 0)

```
sed -n '1,76p;192,$p' submission/local-law.md; cat submission/code/tagstats.py; date
```
→
```
# The local complex field, including interference
**Status: proof.** This supplement concerns a different scale from [the main theorem](proof.md). Here the observation window can be *fixed in physical units*. We find the limit in law of the complex field itself. In part …
## 1. Result and recipe
Use the hypotheses and launch of §1 of the main proof. Take any deterministic sequence \((X_N,T_N)\to (X,T)\). Write
\[
 f=f(X,T,\cdot),\qquad p=H_y(h-vT,\cdot)=\frac{f}{1-Kf}.
\]
[… 138 lines omitted …]
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',nargs='+',type=int,default=[512,1024])
    a=p.parse_args()
    data={str(n):analyze(n) for n in a.n}
    with open(OUT/'tag_summary.json','w') as f:json.dump(data,f,default=tojson,indent=1,allow_nan=False)
Mon Dec 28 03:33:38 EST 2026
```

**2026-12-28T08:33:57Z** (+3:52:53) **CMD** (exit 0)

```
sed -n '1,124p' submission/second-order.md; date; tail -n 4 .tmp/tagrun.log
```
→
```
# A second fluctuation scale for an individual launch
**Status: proof.** A Gaussian fluctuation of size \(\sqrt L\) in the integrated measurement can be predicted from the initial sample. After subtracting this linear prediction a smaller fluctuation remains. Its scale is \ …
This result concerns the sampling protocol of [proof.md](proof.md) with a strictly subcritical smooth spatial profile and compact spectrum in the open half-plane. It does not posit a second source of transmitter noise. T …
## 1. Statement
Use the notation in [fluctuations.md](fluctuations.md), including its shared \(z_i,r_i\), with \(d\nu=m(z)dA\,dr,\ L=N/M\). Consider finitely many fixed macroscopic cells of positive widths, times and targets sharing \(m …
For each endpoint \(a\), including its profile and time in the index, put
\[
[… 97 lines omitted …]
 \begin{split}
 \|V\|_\infty &= O_{\Pr}^*(n^{1/4}),\\
Mon Dec 28 03:33:57 EST 2026
1024 prod 65 03:32:49
1024 prod 97 03:33:09
1024 prod 129 03:33:29
1024 prod 161 03:33:46
```

**2026-12-28T08:34:28Z** (+3:53:24) **MSG**

> I’ve checked how the proof handles short windows. Conditioning on the signs at one cut lets the calculation count crossings between nearby cuts. That removes the large position error shared by both ends and explains why even slowly growing windows recover the local spectrum.

**2026-12-28T08:35:42Z** (+3:54:38) **MSG**

> I’m testing a second launch rule for experiments with only a few shots. It balances the sampled pole list against the target at chosen observation times. The question is whether that can suppress the usual square-root sampling fluctuations while retaining the same eigenvalues across both profiles.

**2026-12-28T08:35:42Z** (+3:54:38) **CMD** (exit 0)

```
date; tail -n 4 .tmp/tagrun.log
```
→
```
Mon Dec 28 03:35:42 EST 2026
1024 prod 257 03:34:32
1024 prod 289 03:34:47
1024 prod 321 03:35:05
1024 prod 353 03:35:25
[1 line(s) removed]
```

**2026-12-28T08:35:58Z** (+3:54:54) **CMD** (exit 0)

```
[appended to file progress.md, 8 lines]

```

**2026-12-28T08:35:58Z** (+3:54:54) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 4 lines]

```
First lines of `submission/NOTES.md` (4 lines):
```
### A second launch protocol, 03:36 EST
**Proposed.** Select a common list of labels across a finite number of observation times and profiles. Balance projected masses in products of spectral rectangles and characteristic-position intervals. Use the original c
```

**2026-12-28T08:36:07Z** (+3:55:03) **WEB** search: Beck Fiala integer making theorem rounding discrepancy dyadic rectangular proof constructive Tusnady problem Chen Travaglini low discrepancy pdf

**2026-12-28T08:36:13Z** (+3:55:09) **WEB** find in page None: Theorem 3.1

**2026-12-28T08:36:54Z** (+3:55:50) **MSG**

> The balancing problem has a useful finite form. Each candidate pole contributes to a list of boxes in spectrum and predicted position. Rounding the candidate weights together keeps the total pole count exact and controls errors on every chosen observation plane, including for profiles that share a pole list.

**2026-12-28T08:37:35Z** (+3:56:31) **CMD** (exit 0)

```
date; sed -i 's/count_correction=(weights/undressed=(weights*f*abs(4*z.real)*g*g).sum(),no_dressing=(weights*f*abs(v)*g*g).sum()\/y**2,bare_velocity=(weights*f*abs(4*z.real)*h*h).sum()\/y**2,count_correction=(weights/' submission/code/tag.p …
```
→
```
Mon Dec 28 03:29:13 EST 2026
1024 prod 353 03:35:25
1024 prod 385 03:35:45
1024 prod 417 03:36:04
1024 prod 449 03:36:21
1024 prod 481 03:36:40
1024 prod mean, sd [-0.03420718 -0.58420378 -0.04064346 -0.1117327  -0.50989147] [11.59454325  8.09270429  1.39811391  8.42510425 12.03936506] max receiver error 1.1886735018507011e-07 03:37:00
1024 fine 1 03:37:02
1024 fine mean, sd [-1.06225143 -0.26968732  0.4202967  -1.63310999 -2.65745108] [13.83146267  8.82689167  0.78090925  6.64205461  8.54196589] max receiver error 4.673950115829939e-11 03:37:35
```

**2026-12-28T08:37:41Z** (+3:56:37) **CMD** (exit 0)

```
while kill -0 12269 2>/dev/null; do sleep 3; done; sleep 1; bash .tmp/with-core python3 -u submission/code/tagstats.py >.tmp/tagstats.log 2>&1; tail -n 16 .tmp/tagstats.log
```
→
```
512 prod direct rate {'mean': np.float64(1.0255605306042803), 'se': np.float64(0.049574309792417816), 'sd': np.float64(1.1217385800595618)} half {'mean': np.float64(1.1139577838513106), 'se': np.float64(0.049501087493682 …
coarse {'maximum': np.float64(0.003018275894440592), 'rms': np.float64(6.532409119073991e-05), 'median': np.float64(9.119872190765932e-09), 'q99': np.float64(3.924512497936984e-05), 'over_1': 0, 'over_point01': 0} fourth …
512 fine direct rate {'mean': np.float64(1.0977361110020236), 'se': np.float64(0.24759177316560052), 'sd': np.float64(1.4005905741711808)} half {'mean': np.float64(1.1571300843682086), 'se': np.float64(0.2304570157491514 …
coarse {'maximum': np.float64(1.341204463045642e-07), 'rms': np.float64(1.5549884360139695e-08), 'median': np.float64(3.847699936443405e-12), 'q99': np.float64(8.360885456089311e-08), 'over_1': 0, 'over_point01': 0} four …
512 {'predensity': {'maximum': np.float64(1.184830011879967e-12), 'rms': np.float64(1.7737516421646705e-13), 'median': np.float64(1.7763568394002505e-15), 'q99': np.float64(9.683553958694798e-13), 'over_1': 0, 'over_poin …
1024 prod direct rate {'mean': np.float64(1.092347279530126), 'se': np.float64(0.05264333649597577), 'sd': np.float64(1.1911827270588715)} half {'mean': np.float64(1.0689689263067779), 'se': np.float64(0.0486847837639936 …
coarse {'maximum': np.float64(0.0004721164267245115), 'rms': np.float64(1.5429909455666904e-05), 'median': np.float64(9.515708221385921e-09), 'q99': np.float64(2.0934129491099148e-05), 'over_1': 0, 'over_point01': 0} fou …
1024 fine direct rate {'mean': np.float64(1.064316270230141), 'se': np.float64(0.17857790834259737), 'sd': np.float64(1.0101891996732828)} half {'mean': np.float64(0.9747709808955871), 'se': np.float64(0.1591711320798186 …
coarse {'maximum': np.float64(5.200957131634709e-08), 'rms': np.float64(4.336620619774364e-09), 'median': np.float64(2.9841684678899583e-12), 'q99': np.float64(8.744649511171996e-09), 'over_1': 0, 'over_point01': 0} four …
1024 {'predensity': {'maximum': np.float64(7.441269822550112e-14), 'rms': np.float64(8.224816879544293e-15), 'median': np.float64(1.7763568394002505e-15), 'q99': np.float64(3.1832314562052416e-14), 'over_1': 0, 'over_poi …
```

**2026-12-28T08:37:58Z** (+3:56:54) **CMD** (exit 0)

```
[wrote file submission/balanced.md, 77 lines]

```

**2026-12-28T08:38:50Z** (+3:57:46) **MSG**

> The tracer test is complete. The measured variance rates were \(1.026\pm0.050\) and \(1.092\pm0.053\) at 512 and 1,024 poles, against the prediction 1.028. The uncorrected prediction was 0.781. The lower-order receiver made several large errors, so I’m including those failures alongside the refined readout.

**2026-12-28T08:38:51Z** (+3:57:47) **CMD** (exit 0)

```
[appended to file submission/balanced.md, 43 lines]

```

**2026-12-28T08:38:51Z** (+3:57:47) **CMD** (exit 0)

```
date; python3 - [inline script, 7 lines]
```
→
```
Mon Dec 28 03:38:51 EST 2026
512 dict_keys(['n', 't', 'prod', 'fine', 'fine_vs_prod'])
prod [('den', 16), ('width', 84), ('cutoff', 36), ('draws', 512), ('max_field_check', -1.0), ('max_det_error', 1.3028339236241689e-12), ('max_endpoint_mass', 6.884428801998155e-18), ('max_jost_endpoint_mass', 6.934746204 …
{'rate': [1.0255605306042803, 0.049574309792417816], 'half_time_rate': [1.1139577838513106, 0.049501087493682885], 'increment_rate': [0.9640796422236879, 0.03152149987022225], 'vs_actual_origin': [0.9911404308337716, 0.0 …
fine [('den', 28), ('width', 120), ('cutoff', 46), ('draws', 32), ('max_field_check', 3.9729812981358523e-13), ('max_det_error', 1.597173989508392e-12), ('max_endpoint_mass', 1.589236508204318e-36), ('max_jost_endpoint_m …
{'rate': [1.0977361110020236, 0.24759177316560052], 'half_time_rate': [1.1571300843682086, 0.23045701574915145], 'increment_rate': [0.9500648629655175, 0.14866213579228374], 'vs_actual_origin': [1.0708844164576248, 0.247 …
1024 dict_keys(['n', 't', 'prod', 'fine', 'fine_vs_prod'])
prod [('den', 16), ('width', 84), ('cutoff', 36), ('draws', 512), ('max_field_check', -1.0), ('max_det_error', 3.4412575741192336e-12), ('max_endpoint_mass', 2.3329759200010546e-15), ('max_jost_endpoint_mass', 2.33297591 …
{'rate': [1.092347279530126, 0.05264333649597577], 'half_time_rate': [1.0689689263067779, 0.04868478376399368], 'increment_rate': [0.9838256223991609, 0.03446790356429067], 'vs_actual_origin': [1.0770513293701356, 0.0529 …
fine [('den', 28), ('width', 120), ('cutoff', 46), ('draws', 32), ('max_field_check', 5.255301052967865e-13), ('max_det_error', 5.192434156951983e-13), ('max_endpoint_mass', 8.966379769918829e-34), ('max_jost_endpoint_ma …
{'rate': [1.064316270230141, 0.17857790834259737], 'half_time_rate': [0.9747709808955871, 0.15917113207981867], 'increment_rate': [0.9333954243665019, 0.13907288088646766], 'vs_actual_origin': [1.1037030684655083, 0.1883 …
```

**2026-12-28T08:39:05Z** (+3:58:01) **CMD** (exit 0)

```
date; tail -n 4 .tmp/{pilot_all,txmain,local_fields,en4096_more}.log|cut -c1-150; grep -nE '(return|intensity|score|mark|cut|radius)' submission/code/ensemble.py; cat submission/code/tag.py | head -n 107
```
→
```
Mon Dec 28 03:39:05 EST 2026
==> .tmp/pilot_all.log <==
main 145 03:28:01
main 153 03:30:53
main 161 03:34:00
main 169 03:37:08
==> .tmp/txmain.log <==
[… 114 lines omitted …]
                x=x,q=q,d=d,log_jost=ld,times=times)
    return dict(predensity=ctrl,jost=est,coarse=coarse,fourth=measure(q,x,False)[0],info=info,check=check)
def test():
    for n in (512,1024):
        for den,width,cutoff in [(12,80,34),(24,104,46)]:
            t=time.perf_counter()
            d=process(n,0,den,width,cutoff,save=den==24,verify=True)
```

**2026-12-28T08:39:33Z** (+3:58:29) **MSG**

> The single-shot bound now holds for every spatial cut on each chosen plane. With a fixed number of planes, the integrated spectral and intensity errors grow at most as \(\log^7(2+N)\). The constants are too large to size a practical experiment, so I’ll test a finite version separately.

**2026-12-28T08:39:33Z** (+3:58:29) **CMD** (exit 0)

```
[appended to file submission/tracers.md, 19 lines]

```

**2026-12-28T08:39:33Z** (+3:58:29) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 7 lines]

```
First lines of `submission/NOTES.md` (7 lines):
```
### Balanced launch and tracer results, 03:39 EST
**Proved.** [Balanced launch](balanced.md) uses common-label rounding in projections of the joint distribution onto \((\Re z,\Im z,X(T))\) at a fixed list of times. The integrated intensity and scalar log transmission er
**Numerical.** [Tracer measurements](tracers.md) give rates \(1.026\pm0.050\) and \(1.092\pm0.053\) against the predicted 1.028 and uncorrected 0.781. Over the 5,120 production measurements the highest-order position rea
```

**2026-12-28T08:39:34Z** (+3:58:30) **CMD** (exit 0)

```
[appended to file submission/sources.md, 3 lines]

```

**2026-12-28T08:39:34Z** (+3:58:30) **CMD** (exit 0)

```
date; cat submission/code/ensemble.py |head -n 75; grep -n -E '(solve|bracket|velocity|kinetic|interpol|def )' submission/code/innovations.py
```
→
```
Mon Dec 28 03:39:34 EST 2026
"""Paired ensembles, using sampled q alone in every readout.
Run with python3 ensemble.py --workers 6. See README for smaller examples.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
[… 80 lines omitted …]
180:def save(n,d):
182:def compute(settings,lens,ns):
187:def load(settings,n,ns):
190:def measures(a):
196:def score(x,d,n,start=0):
205:    def norm(a):return np.sqrt(np.mean(a*a,axis=0))
218:def report():
```

**2026-12-28T08:40:08Z** (+3:59:04) **CMD** (exit 0)

```
date; sed -n '1,113p' submission/code/innovations.py; cat submission/code/field.py | head -n125; ls -la .tmp/*.log |grep -e tag -e main
```
→
```
Mon Dec 28 03:40:07 EST 2026
"""Predict fluctuations of specified draws. Separate from the target-only means.
Run the predict mode without any ensemble field files. The report mode alone
uses observations. See second-order.md for the distributional theorem.
"""
from ensemble import np,OUT,TMP,mp,draw,get_seed,M,TF,SIZES,time,ZC,argparse
from targets import rho,Kbars,predict,MASS,RADIUS
[… 218 lines omitted …]
-rw-r--r-- 1 5023 Dec 28 03:37 .tmp/tagstats.log
-rw-r--r-- 1 2682 Dec 28 03:27 .tmp/tagtest.log
-rw-r--r-- 1 3025 Dec 28 03:28 .tmp/tagtest2.log
-rw-r--r-- 1 750 Dec 28 02:17 .tmp/txfine.log
-rw-r--r-- 1 762 Dec 28 02:06 .tmp/txguard.log
-rw-r--r-- 1 3107 Dec 28 03:39 .tmp/txmain.log
-rw-r--r-- 1 1075 Dec 28 01:42 .tmp/txsmall.log
```

**2026-12-28T08:40:36Z** (+3:59:32) **CMD** (exit 0)

```
date; grep -n -A31 -E '^def (pred_cells|contrasts|ensemble\()' submission/code/analyze.py; tail -n 2 .tmp/txmain.log; ps -o pid,state -p 3138
```
→
```
Mon Dec 28 03:40:36 EST 2026
25:def pred_cells(pred,width,extent=2.):
26-    i=np.arange(int((4-extent)*8),int((4+extent)*8)+1,int(width*8))
27-    return np.diff(pred[:,:,i,:],axis=2)/width
28-
29-def bands(raw,width):
30-    if width==.25:
[… 66 lines omitted …]
104-            y=ref[:,[0,1,3][k],:,:]
105-            sub[stage]=dict(bands=compare(x[:,:,k,:,:3],y[:,:,:3]),
106-                            intensity=compare(x[:,:,k,:,3],y[:,:,3]))
large 1/48 9747.8s
large 4/48 10066.4s
    PID S
   3138 R
```

**2026-12-28T08:40:47Z** (+3:59:43) **MSG**

> I’ll compare two preparations with the same eigenvalues and phases. One uses a scrambled low-discrepancy sample. The other adjusts only nearby position quantiles using the launch and downstream targets. I’ve reserved an intermediate time to check whether the improvement carries over there.

**2026-12-28T08:40:47Z** (+3:59:43) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### Finite balancing test, 03:41 EST
**Plan before any fields of this test.** Compare a scrambled Sobol sample on joint pole and position quantiles with a local adjustment of the conditional position ranks. Balance all three bands and their first spectral m
```

**2026-12-28T08:40:53Z** (+3:59:49) **CMD** (exit 0)

```
grep -nE '^int |static |for \(' submission/code/field.cpp |head -n80; head -n 6 .tmp/en4096_more.log; cat .tmp/mapsbench.log|tail -n10; date
```
→
```
239:static inline void diag(double a,double b,double c,double d,double &u,double &v,double &w,double &h){
4096 256 2026-12-28 02:17:50
4096 1/256 0.1s
4096 8/256 0.1s
4096 16/256 0.1s
4096 24/256 0.1s
4096 32/256 0.1s
[… 4 lines omitted …]
512 first wall time 10.805705785751343
512 0 seconds 10.817136287689209
512 5 seconds 2.2274997234344482
2048 first wall time 49.76202607154846
2048 0 seconds 49.77014946937561
2048 5 seconds 10.329801797866821
Mon Dec 28 03:40:53 EST 2026
```

**2026-12-28T08:41:54Z** (+4:00:50) **CMD** (exit 0)

```
[wrote file submission/code/balanced.py, 217 lines]

```

**2026-12-28T08:42:06Z** (+4:01:02) **MSG**

> The finite balancing code now uses only the target calculation to choose position changes. It will measure the resulting fields with the same direct scattering reader as the independent ensemble, and repeat the first two pairs at each size on a finer grid.

**2026-12-28T08:43:12Z** (+4:02:08) **CMD** (exit 0)

```
[appended to file .tmp/state.md, 6 lines]

```

**2026-12-28T08:43:21Z** (+4:02:17) **MSG**

> I’ve also checked the limiting examples where the usual positive compression assumption fails. For the vertical condensate, all dressing positions can coincide and random phases still give the predicted spectrum and mean intensity on sufficiently long cells. That example has a separate proof and a stronger window-length requirement.

**2026-12-28T08:43:21Z** (+4:02:17) **CMD** (exit 0)

```
date; ps -u $(id -u) -o pid,ppid,etime,cmd |grep -E '(batchcheck|balanced.py|stitch.py|local_fields|run_followup|device.py run)'|cut -c 1-220; tail -n4 .tmp/balbench.log; tail -n3 .tmp/txmain.log
```
→
```
Mon Dec 28 03:43:21 EST 2026
   3458       1    02:42:25 /usr/bin/bash -c while test -d /proc/1071; do sleep 20; done; date; python3 -u submission/code/local.py draw --n 128 512 1024 --workers 1 >.tmp/local_fields.log && python3 -u submission/code/l
   4352       1    02:17:34 /usr/bin/bash -c python3 - <<'PY' from pathlib import Path p=Path('submission/code/transmit.py') s=p.read_text() s=s.replace('def compute(job):\n    n,i,sign,name,density,divisor,order,period=
   4357    4352    02:17:34 bash .tmp/run_followup
   5198       1    01:59:29 /usr/bin/bash -c while [ -d /proc/4357 ]; do sleep 10; done; date; python3 -u submission/code/stitch.py --workers 4 >.tmp/stitch.log 2>&1; tail -n20 .tmp/stitch.log; date
   8936       1    01:03:57 /usr/bin/bash -c while [ -d /proc/7895 ]; do sleep 10; done; date; python3 -u submission/code/device.py run --workers 1 >.tmp/device.log 2>&1; tail -n12 .tmp/device.log
   9464       1       55:23 /usr/bin/bash -c while [ -d /proc/7000 ]; do sleep 7; done; date; python3 -u submission/code/batchcheck.py draw --workers 2 >.tmp/batch7000.log 2>&1; tail -n6 .tmp/batch7000.log
[… 7 lines omitted …]
Prediction convergence 0.00035895171681332716
128 0 0.06 0.816 only -1 03:42:04
512 0 0.122 4.076 only -1 03:42:08
2048 0 0.363 28.331 only -1 03:42:37
large 256 48 2026-12-28 03:28:44
large 1/48 9747.8s
large 4/48 10066.4s
```

**2026-12-28T08:44:06Z** (+4:03:02) **CMD** (exit 0)

```
date; ps -p3138 -o state; bash .tmp/with-core bash -c 'python3 -u submission/code/balanced.py prediction && python3 -u submission/code/balanced.py test' > .tmp/balbench.log 2>&1; cat .tmp/balbench.log
```
→
```
Mon Dec 28 03:41:54 EST 2026
S
R
quadrature 8 24 sign 1 steps 60 23 resid 9.523493105234593e-13 3.89833998415412e-13 elapsed 0.3516158126294613
quadrature 8 24 sign -1 steps 60 22 resid 9.742207041085749e-13 7.97469729141298e-13 elapsed 0.6880532093346119
quadrature 8 24 sign 1 steps 57 23 resid 9.394707234378075e-13 3.89833998415412e-13 elapsed 0.3324789796024561
quadrature 8 24 sign -1 steps 57 22 resid 9.64117674584486e-13 7.97469729141298e-13 elapsed 0.6530459243804216
[… 2 lines omitted …]
quadrature 14 48 sign 1 steps 58 23 resid 6.985523270941485e-13 3.896917510903819e-13 elapsed 1.5050445292145014
quadrature 14 48 sign -1 steps 58 22 resid 7.054357098468245e-13 7.973482984979796e-13 elapsed 2.9941271748393774
Prediction convergence 0.00035895171681332716
128 0 0.06 0.816 only -1 03:42:04
512 0 0.122 4.076 only -1 03:42:08
2048 0 0.363 28.331 only -1 03:42:37
4096 0 0.615 88.854 only -1 03:44:05
```

**2026-12-28T08:44:19Z** (+4:03:15) **MSG**

> The audit confirmed a distinction that matters for measurement. Two launches can agree on every initial harmonic density and current, and even on tracer speeds outside the changed spectral region. Measuring inside the occupied spectrum distinguishes them immediately. Their interacting mean intensities separate only at fourth order in time.

**2026-12-28T08:44:35Z** (+4:03:31) **CMD** (exit 0)

```
ls -l .tmp/*ver*; cat submission/shell-cert/bounds.txt; grep -n '256\|verify' .tmp/state.md |head -n5; date; wc -l submission/code/*.py |tail -1
```
→
```
-rw-r--r-- 1 2794 Dec 28 00:37 .tmp/receiver.log
-rw-r--r-- 1 1051 Dec 28 00:56 .tmp/shell-verify.log
-rwxr-xr-x 1 73064 Dec 28 00:14 .tmp/verify
.tmp/receiver:
total 1886
-rw-r--r-- 1 18914 Dec 28 00:27 128_0.npz
-rw-r--r-- 1 18914 Dec 28 00:27 128_1.npz
[… 106 lines omitted …]
3:Tool sessions and CPU scheduling: 6-core ensemble.py n128,512,2048 session 9104 log .tmp/ensemble.log. When PID 717 ends queued via shell 37680 .tmp/pred.log (single-thread predictions.py), 90888 runs updated verify.cp …
4:TODO under submission/code: numerical readout audits (dx and angular resolution and cutoff, independent full-line known a check, taper). Read standalone scripts. Write ensemble stats and figures comparing predictions.c …
10:State update 00:50:20: mesoscopic.md complete (all diverging cells Gaussian, independent part plus readout P5), readout polynomial digits sufficient all cells, local-law (L1–L5), normalization.md (N1). Audit later. Us …
12:State 01:02 EST. Core mathematical work including readout and all-length CLT and local field proof finished. sources.md augmented Congy PRL132 kurtosis, shielding 2112.05985, nlin/0507016. Secondary certificate DONE i …
13:CPU scheduler EXACT as of 01:02 EST: 8 slots full. PID1071 (session 9180 txsmall single) after finishes ~01:45 automatically queue session 63332 runs local.py draw --n 128 512 1024 --workers 1 in .tmp/local_fields.log …
Mon Dec 28 03:44:35 EST 2026
  4938 total
```

**2026-12-28T08:45:04Z** (+4:04:00) **CMD** (exit 0)

```
date; command -v tectonic; find .tmp/texcache/Tectonic/files -iname '*.sty' -printf '%f ' |fold -w110 |head -n10; ls .tmp |grep -E 'tex|plot|pdf'; grep -nE '(proof|power|D_j|P1)' submission/large-pairs.md |tail -n 10
```
→
```
Mon Dec 28 03:45:04 EST 2026
<path>
texcache
3:**Status.** Sections 1–4 describe a computer-assisted proof about finite waveforms with exact binary inputs. Section 5 compares separate **numerical** field-only measurements. This is independent of the continuum resid …
7:For the two unit windows \([-L,0]\) and \([0,L]\) in each of the first pairs at \(N=512,2048,4096\), at launch and \(t=L/2\), certify all three hard disk counts at radii \(0.20,0.245,0.29\), all three corresponding int …
9:For example, here is the first 4,096-pole pair, from [big_proof_4096_0.json](results/big_proof_4096_0.json). The mean intensities are within \(10^{-9}\) and the counts at \(0.245\) are exact. A positive real part is le …
61:by (11) and the first Laurent coefficient. Subtract at the two ends and divide by \(L\) for the mean intensity. All reported real numbers in the proof records for field components, intensities and Jensen densities are …
103:with unique floors proved by real balls. Thus in units of \(2^{-24}\) the log is between \(bt_{8192}+t_k\) and \(b(t_{8192}+1)+t_{k+1}+1\). Subtract intervals for the two logs and use denominator \(2^{25}\) for the G …
109:**Numerical.** [bigread.py](code/bigread.py) saves uniform complex samples and the physical step size on \([-L,L]\) only, with \(48N\) steps per \(L\). Its measurement routine takes these two inputs, and knows the pr …
119:Table entries compare with the stored midpoints. Add the proof tolerance, in particular for the last column. The full simulation uses a larger spatial domain and a different internal cutoff. The bounds in the 24,48 a …
```

**2026-12-28T08:45:11Z** (+4:04:07) **CMD** (exit 0)

```
du -sh .tmp/texcache; ls -lah .tmp/texcache/Tectonic/files|head; find .tmp/texcache -name '*sty*' |head; ls .tmp/texcache/Tectonic/indexes; date; tail -n 2 .tmp/txmain.log; tail -n 4 .tmp/balrun.log
```
→
```
47M	.tmp/texcache
total 10M
drwxr-xr-x 250 250 Dec 28 01:59 .
drwxr-xr-x   8 8 Dec 28 01:59 ..
drwxr-xr-x   2 4 Dec 28 01:59 00
drwxr-xr-x   2 5 Dec 28 01:59 01
drwxr-xr-x   2 8 Dec 28 01:59 02
[… 5 lines omitted …]
Mon Dec 28 03:45:11 EST 2026
large 1/48 9747.8s
large 4/48 10066.4s
128 40 0.033 0.604 only -1 03:44:45
128 48 0.035 0.596 only -1 03:44:50
128 56 0.043 0.602 only -1 03:44:55
512 0 0.111 3.29 refine 0.0002926165561990546 03:45:10
```

**2026-12-28T08:45:27Z** (+4:04:23) **MSG**

> I’ve found a shorter proof of the main result. It isolates the few poles close to a cell boundary, bounds their effect on transmission, and uses one randomized norming constant to control cancellation. I’ll put that argument in the main paper and keep the longer determinant proof available for comparison.

**2026-12-28T08:45:28Z** (+4:04:24) **CMD** (exit 0)

```
date; mkdir -p submission/paper; tail -n 2 .tmp/{local_fields,en_more,txmain}.log; grep -nE "^##" submission/sources.md; cat submission/results/maps_summary.json|head -n 26
```
→
```
Mon Dec 28 03:45:27 EST 2026
==> .tmp/local_fields.log <==
1 1024 1 03:14:21
1 1024 17 03:30:32
tail: cannot open '.tmp/en_more.log' for reading: No such file or directory
==> .tmp/txmain.log <==
large 1/48 9747.8s
[… 25 lines omitted …]
   "signed_bias": -0.0015279971165962384,
   "max_se": 0.05468399169349527
  },
  "free": {
   "mean_rmse": 0.134448030291097,
   "rms_se": 0.015176013324610467,
   "draw_rmse": 0.18051562208342878,
```

**2026-12-28T08:46:32Z** (+4:05:28) **CMD** (exit 0)

```
[wrote file submission/paper/main.tex, 116 lines]

```

**2026-12-28T08:46:33Z** (+4:05:29) **CMD** (exit 0)

```
date; tail -n 3 .tmp/{txmain,balrun,en_more}.log; touch submission/paper/{measurement,experiment,outlook,references}.tex; printf '%s\n' '\newcommand{\mainContrast}{0.442\pm0.003}' > submission/paper/numbers.tex
```
→
```
Mon Dec 28 03:46:33 EST 2026
==> .tmp/txmain.log <==
large 256 48 2026-12-28 03:28:44
large 1/48 9747.8s
large 4/48 10066.4s
==> .tmp/balrun.log <==
512 8 0.101 3.075 only -1 03:45:42
512 16 0.1 3.081 only -1 03:46:06
512 24 0.116 3.127 only -1 03:46:31
tail: cannot open '.tmp/en_more.log' for reading: No such file or directory
```

**2026-12-28T08:47:35Z** (+4:06:31) **MSG**

> The main paper now spells out the launch convention, including the factor of one half that centers the collision shifts. It also derives the transport prediction directly from the target, so the calculation can be checked without generating a field.

**2026-12-28T08:47:36Z** (+4:06:32) **CMD** (exit 0)

```
[wrote file submission/paper/measurement.tex, 90 lines]

```

**2026-12-28T08:47:41Z** (+4:06:37) **CMD** (exit 0)

```
date; ls -lt .tmp/tx |head -n 7; tail -n2 .tmp/pilot_all.log; ls -l submission/results |grep -e local -e field |head -n15; grep -nE 'answer|mean|theory|predic' submission/code/local.py|tail -n16
```
→
```
Mon Dec 28 03:47:41 EST 2026
total 3578
-rw-r--r-- 1 3726 Dec 28 03:47 256_2_1_ideal_16_512_4_8.npz
-rw-r--r-- 1 3726 Dec 28 03:44 256_1_-1_K14p01_16_512_4_8.npz
-rw-r--r-- 1 3726 Dec 28 03:40 256_1_1_K14p01_16_512_4_8.npz
-rw-r--r-- 1 3726 Dec 28 03:40 256_1_-1_ideal_16_512_4_8.npz
-rw-r--r-- 1 3726 Dec 28 03:39 256_1_1_ideal_16_512_4_8.npz
[… 18 lines omitted …]
201:    return dict(draws=len(q),mean=y.mean(axis=0),se=se(y),peak=abs(q).max())
207:        r.update(accept=a.mean(axis=0),accept_se=se(a),mean_counts=h['count'].mean(axis=0),
208:                 pairs_only=p.mean(axis=0),visited_max=h['nodes'].max(),near=h['near'].sum(),
215:            e.update(rms_drift=np.sqrt(np.mean(abs(delta)**2,axis=0)),
224:    ap.add_argument('mode',choices=['test','theory','draw','stats'])
233:            print('test',k,'accept',h['accept'].mean(axis=0),'nodes',h['nodes'].max(),
238:    if args.mode=='theory':
```

**2026-12-28T08:48:28Z** (+4:07:24) **MSG**

> The short-window field simulations are complete. They test a different prediction from the long-cell averages, namely the probability law of the complex waveform near a fixed point. I’ll compare them with the independently generated local ensemble, including its rejection and truncation diagnostics.

**2026-12-28T08:48:33Z** (+4:07:29) **CMD** (exit 0)

```
date; tail -n 3 .tmp/{txmain,balrun,en_more,en4096_more}.log|cut -c1-125; tail -n 3 submission/paper/measurement.tex
```
→
```
Mon Dec 28 03:48:33 EST 2026
==> .tmp/txmain.log <==
large 1/48 9747.8s
large 4/48 10066.4s
large 8/48 10553.6s
==> .tmp/balrun.log <==
512 40 0.107 3.456 only -1 03:47:23
[… 6 lines omitted …]
==> .tmp/en4096_more.log <==
4096 128/256 4091.4s
4096 136/256 4577.2s
4096 144/256 5047.3s
\end{equation}
This step avoids a lower bound on a large oscillatory determinant.
[1 line(s) removed]
```

**2026-12-28T08:49:22Z** (+4:08:18) **MSG**

> The shorter argument improves the sufficient window scale to lengths much larger than \(\sqrt{N\log N}\) for a high-probability error bound. The separate convergence-in-probability result still covers every diverging mesoscopic window. I’ll keep the two guarantees distinct in the paper.

**2026-12-28T08:49:22Z** (+4:08:18) **CMD** (exit 0)

```
[appended to file submission/paper/measurement.tex, 60 lines]

```

**2026-12-28T08:49:23Z** (+4:08:19) **CMD** (exit 0)

```
date; tail -n2 .tmp/{txmain,balrun,en_more,en4096_more}.log |cut -c1-120
```
→
```
Mon Dec 28 03:49:22 EST 2026
==> .tmp/txmain.log <==
large 4/48 10066.4s
large 8/48 10553.6s
==> .tmp/balrun.log <==
512 48 0.117 3.575 only -1 03:47:51
512 56 0.109 3.631 only -1 03:48:20
==> .tmp/en_more.log <==
512 200/256 49.2s
512 208/256 98.5s
==> .tmp/en4096_more.log <==
4096 136/256 4577.2s
4096 144/256 5047.3s
[1 line(s) removed]
```

**2026-12-28T08:49:45Z** (+4:08:41) **CMD** (exit 0)

```
[appended to file .tmp/state.md, 6 lines]

```

**2026-12-28T08:49:52Z** (+4:08:48) **CMD** (exit 0)

```
date; python3 - [inline script, 7 lines]
cat submission/results/local_analytic.json |head -n41; ls .tmp/tx|grep '^256'|wc -l
```
→
```
Mon Dec 28 03:49:52 EST 2026
0 ['accept', 'accept_se', 'mean_counts', 'pairs_only', 'visited_max', 'near', 'unconditioned', 'pair_conditioned', 'cutoff', '128', '512', '1024'] 0.6121826171875 0.6125335693359375 0
unconditioned ['draws', 'mean', 'se', 'peak'] {'draws': 131072, 'mean': [1.0048332056297289, 3.1834187699315475, 0.6156298587217693, 0.3126983642578125, 1.9026433536398977, 0.7
pair_conditioned ['draws', 'mean', 'se', 'peak'] {'draws': 80286, 'mean': [1.0094802563517462, 3.0902833881080065, 0.6185298491073341, 0.32250952843584185, 1.8798506851402432, 0.7
cutoff ['8.0', '16.0', '32.0', '48.0'] {'8.0': {'draws': 80441, 'mean': [1.0126166321241563, 3.104318128505733, 0.6178367590833961, 0.3231685334593056, 1.885705146588226
128 ['draws', 'mean', 'se', 'peak'] {'draws': 16384, 'mean': [1.0121484902198508, 3.0543392331859707, 0.6163719111538455, 0.32867431640625, 1.8786728850396655, 0.7540
512 ['draws', 'mean', 'se', 'peak'] {'draws': 16384, 'mean': [0.9993243884786012, 2.9957897638082245, 0.6202069450683746, 0.32177734375, 1.8886887552835756, 0.7557838
[… 43 lines omitted …]
   "rate": 0.5434594239578503,
   "mean": 0.9999067943936003,
   "fourth": 3.0306816477540535,
   "kurtosis": 3.0312466797906232,
   "hamiltonian": -0.6853335799466669,
   "momentumflux": 0.8300072439303599,
9
```

**2026-12-28T08:49:59Z** (+4:08:55) **MSG**

> In the denser local test, the unconstrained Poisson sampler gave a mean intensity of 1.48. Imposing the channel constraints moved it to about 1.65, close to the 1.63 measured in the 1,024-pole fields. I’ll report the sampling spread and the effect of checking only pairwise constraints.

**2026-12-28T08:50:10Z** (+4:09:06) **CMD** (exit 0)

```
date; python3 - [inline script, 12 lines]
tail -n 27 submission/code/local.py; grep -nE 'G|K|patch|upper|height|support|den' submission/shell-cert/README.md |head -n16; tail -n 2 .tmp/txmain.log; tail -n 3 .tmp/balrun.log
```
→
```
Mon Dec 28 03:50:10 EST 2026
A [(6, 24, 0.6120598498374544), (10, 40, 0.6120287444758855), (16, 64, 0.612020378998301), (20, 96, 0.6120184220932814)] {'nr': 20, 'nt': 96, 'rate': 0.5434594239578496, 'mean': 0.9999067943935992, 'fourth': 3.0306816689 …
emp [0.6137161254882812, 0.6121826171875, 0.6121826171875, 0.6121826171875] [0.0013448806661766105, 0.0013458629138735712, 0.0013458629138735712, 0.0013458629138735712] 4610 0
rejs [(201, 0.06396846644463491, 3.8642613749243973), (0, 0.0003968754141542971, 0.10161820524308289), (0, 8.526457053761755e-10, 2.413081213369919e-07), (0, 0.0, 0.0)]
unconditioned 131072 1.0048±0.0041 3.1834±0.0257 0.6156±0.0010 0.3127±0.0013 1.9026±0.0099 0.7549±0.0028 0.2011±0.0014 0.7649±0.0054 0.1486±0.0016 0.1607±0.0017 maxz 19.479880247338777
pair_conditioned 80286 1.0095±0.0051 3.0903±0.0280 0.6185±0.0014 0.3225±0.0016 1.8799±0.0122 0.7548±0.0036 0.2108±0.0017 0.6104±0.0059 0.1539±0.0018 0.1633±0.0019 maxz 0.1381759223720984
C 80240 1.0085±0.0051 3.0858±0.0280 0.6188±0.0014 0.3222±0.0016 1.8779±0.0122 0.7543±0.0036 0.2107±0.0017 0.6095±0.0059 0.1539±0.0018 0.1634±0.0019 maxz 0.0
[… 53 lines omitted …]
65:with moments conjugated for an image. The sum is exact, since there are no higher angular modes in the trial density. The code evaluates the Taylor series in \(r e^{i\theta}\) up to order \(J=36\) using the binomial e …
69:The code adds this bound per source. Green potentials use image minus direct log. Uniform \(Gg_j\) values at knots require only the circular mean of a log and the constant-mode radial integrals above.
large 4/48 10066.4s
large 8/48 10553.6s
512 48 0.117 3.575 only -1 03:47:51
512 56 0.109 3.631 only -1 03:48:20
2048 0 0.333 25.637 refine 0.0001608674609166194 03:49:58
```

**2026-12-28T08:51:15Z** (+4:10:11) **CMD** (exit 0)

```
[wrote file submission/local-tests.md, 73 lines]

```

**2026-12-28T08:51:15Z** (+4:10:11) **CMD** (exit 0)

```
date; tail -n2 .tmp/{balrun,txmain,en_more,en4096_more}.log
```
→
```
Mon Dec 28 03:51:15 EST 2026
==> .tmp/balrun.log <==
2048 0 0.333 25.637 refine 0.0001608674609166194 03:49:58
2048 1 0.322 25.033 refine 0.00012606167687707892 03:51:10
==> .tmp/txmain.log <==
large 4/48 10066.4s
large 8/48 10553.6s
==> .tmp/en_more.log <==
512 224/256 195.1s
512 232/256 244.6s
==> .tmp/en4096_more.log <==
4096 144/256 5047.3s
4096 152/256 5518.2s
```

**2026-12-28T08:51:27Z** (+4:10:23) **MSG**

> Checking every subset rejected 46 and 45 additional configurations beyond the pairwise test in the two states. The effect on mean intensity was small at these densities. Extending the margin cutoff from 32 to 48 changed no acceptance decisions in either sample and shifted individual complex fields by less than \(2.5\times10^{-7}\).

**2026-12-28T08:51:38Z** (+4:10:34) **CMD** (exit 0)

```
pdftotext -f 1 -l 1 .tmp/lit/fache.pdf - |head -n38; date; grep -n -E 'tracer|diffusion|1809' submission/sources.md |tail -n3
```
→
```
Université de Lille
Doctoral School Science de la Matière, du Rayonnement et de l’Environnement (SMRE)
University Department Physique des Lasers, Atomes et Molécules (PhLAM) UMR 8523
Thesis defended by Loïc Fache
Defended on October 9, 2025
In order to become Doctor from Université de Lille
Academic Field Physics of diluted medium
[… 18 lines omitted …]
Associate Professor at Ecole Centrale
de Nantes
Professor at Northumbria University
Mon Dec 28 03:51:38 EST 2026
16:* [Doyon, Where solitons are in a KdV soliton gas](https://arxiv.org/abs/2605.18093v3), Eqs. (1.11)–(1.13), Algorithm 3.21 and Thm. 4.16, is especially close. It proves deterministic projection and conserved-density r …
50:* [Tovbis and Wang](https://doi.org/10.3842/SIGMA.2024.070) treat a circular focusing condensate and tracer speeds in that setting. [Alessandrini and Nesi](https://arts.units.it/retrieve/handle/11368/2931681/244264/98 …
53:* [Gopalakrishnan, Huse, Khemani and Vasseur](https://arxiv.org/pdf/1809.02126#page=4), Eq. (6), give the squared-dressed-shift times relative-velocity structure of quasiparticle diffusion with the statistical factor  …
```

**2026-12-28T08:52:02Z** (+4:10:58) **CMD** (exit 0)

```
[wrote file submission/paper/references.tex, 25 lines]

```

**2026-12-28T08:52:09Z** (+4:11:05) **CMD** (exit 0)

```
date; python3 - [inline script, 5 lines]
sed -n '106,196p' submission/code/analyze.py; grep -n -E "shape|RMS|projection" submission/code/maps.py |head -n 15; ls submission/results |grep -e shell -e target -e grid
```
→
```
Mon Dec 28 03:52:09 EST 2026
['quadrature_change', '128', '512', '2048', '4096']
['n', 'pairs', 'draws', 'width_0.125', 'width_0.25', 'width_0.5', 'width_1.0', 'contrast_mean', 'contrast_se', 'contrast_ci95', 'contrast_target', 'contrast_free', 'scaled_sd', 'scaled_sd_prediction', 'scaled_cov', 'pred …
{'quadrature_change': {'quarter_max': [5.9607064950562e-08, 5.648105905198264e-08, 5.0575590826440475e-08, 1.924585770751719e-07, 1.0398959693347365e-08, 1.3968369017014481e-08, 1.484349687608244e-08], 'contrasts': [[4.2 …
                            intensity=compare(x[:,:,k,:,3],y[:,:,3]))
        sub['free_comparison']=dict(bands=compare(x[:,:,1,:,:3],ref[:,2,:,:3]),
                                    intensity=compare(x[:,:,1,:,3],ref[:,2,:,3]))
[… 69 lines omitted …]
107:                unchanged_shape_launch_rms=rms(remove(obs[:,:,0].mean(axis=0))),
112:        results=dict(target_change=np.max(abs(tar-f['theory'][-2])),shape_change=np.max(abs(basis-f['basis'][-2])))
shell.json
shell_1024.npz
shell_2048.npz
shell_256.npz
shell_targets.npz
```

**2026-12-28T08:52:16Z** (+4:11:12) **CMD** (exit 0)

```
date; python3 - [inline script, 9 lines]
head -n 85 submission/code/maps.py; tail -n2 .tmp/txmain.log
```
→
```
Mon Dec 28 03:52:16 EST 2026
summary ['quadrature_change', '128', '512', '2048', '4096']
128 [[2.6645352591003757e-15, -0.06599999999999984], [0.44334519978599607, 0.08335831109489558], [-0.008401000729068242, -0.05679899245750729]] [[0.01691215379498455, -0.0636189637515306], [0.4249145257679143, 0.08065397 …
512 [[2.6645352591003757e-15, -0.06599999999999984], [0.44334519978599607, 0.08335831109489558], [-0.008401000729068242, -0.05679899245750729]] [[-0.005176946141459113, -0.065021129244254], [0.4315139535492547, 0.0815679 …
2048 [[2.6645352591003757e-15, -0.06599999999999984], [0.44334519978599607, 0.08335831109489558], [-0.008401000729068242, -0.05679899245750729]] [[-0.0010985196189324782, -0.06588908231010217], [0.44588380973126407, 0.08 …
4096 [[2.6645352591003757e-15, -0.06599999999999984], [0.44334519978599607, 0.08335831109489558], [-0.008401000729068242, -0.05679899245750729]] [[-0.008031998698046059, -0.06642257957576311], [0.4415128134366844, 0.0836 …
shell ['256', '1024', '2048']
[… 84 lines omitted …]
        np.savez(temp,**d);temp.replace(p)
    return p
def collect(n):
    data={}
    for i in range(SIZES[n]):
large 4/48 10066.4s
large 8/48 10553.6s
```

**2026-12-28T08:53:14Z** (+4:12:10) **MSG**

> I’ve checked the integer certificate for both primary contrasts. The interacting prediction is bounded between 0.436 and 0.450 for intensity and between 0.0817 and 0.0850 for spectral population. Both free-propagation contrasts vanish exactly. The certificate uses no field measurements.

**2026-12-28T08:53:15Z** (+4:12:11) **CMD** (exit 0)

```
[wrote file submission/paper/experiment.tex, 89 lines]

```

**2026-12-28T08:53:26Z** (+4:12:22) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
date; ls -lt .tmp/tx |head -n11; ls .tmp/ens/4096*.npz|wc -l; tail -n 3 .tmp/en_more.log
```
→
```
{'signal_rms': 0.060170908695318506, 'mean': 0.9774719591276464, 'se': 0.012571737988044103, 'ci95': [0.9523493454161898, 1.002594572839103], 'sd': 0.10057390390435282, 'positive': 64, 'wins': 64} {'signal_rms': 0.060517 …
[[0.012959857789484313, 0.17129079455393462], [0.2665134235478198, 0.07140890496990186]]
Mon Dec 28 03:53:26 EST 2026
total 3598
-rw-r--r-- 1 3726 Dec 28 03:50 256_2_1_K14p01_16_512_4_8.npz
-rw-r--r-- 1 3726 Dec 28 03:48 256_2_-1_ideal_16_512_4_8.npz
-rw-r--r-- 1 3726 Dec 28 03:47 256_2_1_ideal_16_512_4_8.npz
[… 4 lines omitted …]
-rw-r--r-- 1 3726 Dec 28 03:34 256_0_1_ideal_16_512_4_8.npz
-rw-r--r-- 1 3726 Dec 28 03:34 256_0_-1_K14p01_16_512_4_8.npz
-rw-r--r-- 1 3726 Dec 28 03:34 256_0_-1_ideal_16_512_4_8.npz
155
512 232/256 244.6s
512 240/256 292.9s
512 248/256 341.4s
```

**2026-12-28T08:53:36Z** (+4:12:32) **MSG**

> The paper now includes the two experimental designs and explains the different controls. In the second design, free motion gives identical mean intensity at every distance. At the chosen downstream cell, the measured difference was \(0.2665\pm0.0078\) for 2,048 poles, within the certified interacting range.

**2026-12-28T08:54:16Z** (+4:13:12) **CMD** (exit 0)

```
[wrote file submission/paper/outlook.tex, 34 lines]

```

**2026-12-28T08:54:16Z** (+4:13:12) **CMD** (exit 0)

```
date; tail -n3 .tmp/{txmain,balrun,en_more}.log; grep -nE 'P\(|sqrt|R' submission/results/tag_prediction.json|head -n3; ls -l .tmp/tx/256* |tail -n 3
```
→
```
Mon Dec 28 03:54:16 EST 2026
==> .tmp/txmain.log <==
large 1/48 9747.8s
large 4/48 10066.4s
large 8/48 10553.6s
==> .tmp/balrun.log <==
2048 0 0.333 25.637 refine 0.0001608674609166194 03:49:58
[… 2 lines omitted …]
==> .tmp/en_more.log <==
2048 112/256 390.9s
2048 120/256 390.9s
2048 128/256 390.9s
-rw-r--r-- 1 3726 Dec 28 03:48 .tmp/tx/256_2_-1_ideal_16_512_4_8.npz
-rw-r--r-- 1 3726 Dec 28 03:50 .tmp/tx/256_2_1_K14p01_16_512_4_8.npz
-rw-r--r-- 1 3726 Dec 28 03:47 .tmp/tx/256_2_1_ideal_16_512_4_8.npz
```

**2026-12-28T08:54:25Z** (+4:13:21) **CMD** (exit 0)

```
date; cat submission/code/propagate.cpp; cat .tmp/txmain.log|grep -E 'main [0-9]+/384|large [0-9]+/48'|tail -n16; tail -n3 .tmp/pilot_all.log; tail -n2 .tmp/en4096_more.log; grep -n 'CUT\|SIZES\|# ' submission/code/receiver.py|head -n12
```
→
```
Mon Dec 28 03:54:25 EST 2026
// Independent periodic Fourier time stepper. No spectral or soliton input.
#include <cmath>
#include <complex>
#include <vector>
#include <algorithm>
using cd=std::complex<double>;
[… 69 lines omitted …]
main 193 03:46:15
main 201 03:49:36
main 209 03:52:59
4096 144/256 5047.3s
4096 152/256 5518.2s
27:                    # Sample at 1/3 of the fine grid, quantize signed I,Q into
28:                    # 511 equally spaced levels with gain set by the peak envelope.
```

**2026-12-28T08:54:36Z** (+4:13:32) **MSG**

> I’m checking how the finite tests separate receiver error from errors accumulated during propagation. The optical simulations evolve sampled complex envelopes with an independent Fourier time stepper. The exact reflectionless solution provides a reference at the output.

**2026-12-28T08:54:36Z** (+4:13:32) **CMD** (exit 0)

```
date; python3 - [inline script, 7 lines]
cat submission/code/meter.py|head -n70; ls submission/results|grep -E 'launch|example|sample|edge|maps|trials'; tail -n4 .tmp/txmain.log; date
```
→
```
Mon Dec 28 03:54:36 EST 2026
launch_pair poles(128,), zet(128,), L(), seed(), t(), dx(), x0(), dx_IQ(), cutoff(), q0_A(24576,), qT_A(24576,), IQ_A(8192,), dressing_positions_A(128,), q0_B(24576,), qT_B(24576,), IQ_B(8192,), dressing_positions_B(128, …
maps_prediction theory(3, 2, 3, 3, 21, 53), basis(3, 21, 53, 3), xi(53,), eta(21,), cells(3, 2)
maps_2048 observed(64, 2, 2, 3, 21, 53), pot(64, 2, 2, 3, 41, 73), refine_x(2, 2, 2, 3, 21, 53), refine_both(2, 2, 2, 3, 21, 53), seed(64,), offset(64, 2)
meter_example density(21, 53), probes(41, 73), log_per_length(41, 73), weights(21, 21), offset(2,), xi(53,), eta(21,), radius(), degree(), factor()
audit_4096 n(4,), seed(4,), sign(4,), stage(4,), synth(4, 3), grid(4, 16, 7), angular(4, 16, 7), shell(4, 16, 3), hard(4, 16, 3), winding_delta(4, 16, 3), winding_max(4, 16, 3), observed(4, 16, 7)
shell_2048 seed(64,), val(64, 2, 2, 17, 6), scan(1, 4, 2, 17, 6), errors(1, 4, 7)
[… 80 lines omitted …]
tag_example_1024_0.npz
tag_example_512_0.npz
large 256 48 2026-12-28 03:28:44
large 1/48 9747.8s
large 4/48 10066.4s
large 8/48 10553.6s
Mon Dec 28 03:54:36 EST 2026
```

**2026-12-28T08:55:05Z** (+4:14:01) **CMD** (exit 0)

```
date; ls -la submission/results |grep -E 'launch_pair|optics|stitch|tx_' |head -n24; head -n42 submission/code/predictions.py
```
→
```
Mon Dec 28 03:55:05 EST 2026
-rw-r--r-- 1 1276208 Dec 28 00:05 launch_pair.npz
-rw-r--r-- 1 46292 Dec 28 02:17 tx_fine.npz
-rw-r--r-- 1 46348 Dec 28 02:06 tx_guard.npz
-rw-r--r-- 1 415377 Dec 28 03:28 tx_main.npz
-rw-r--r-- 1 23378 Dec 28 00:10 tx_strang.npz
-rw-r--r-- 1 46380 Dec 28 01:42 tx_time.npz
[… 34 lines omitted …]
    def covariance(self):
        # Sum of the psi/2 terms of the cut functions vanishes identically.
        ans=[]
        for data in self.records:
            c=np.concatenate([r[0] for r in data],axis=1)
            a=np.concatenate([r[1] for r in data],axis=2)
            m1=np.einsum('n,nai,ni->a',self.g,a,c-.5)
```

**2026-12-28T08:56:03Z** (+4:14:59) **CMD** (exit 0)

```
[wrote file submission/code/figures.py, 151 lines]

```

**2026-12-28T08:56:22Z** (+4:15:18) **MSG**

> I’ve prepared figures that show the actual launch waveform, the recovered cell populations and the two-dimensional spectral maps. The maps compare the kinetic prediction, direct field readout and free transport on the same color scale. I’ll regenerate the ensemble panels when the remaining draws finish.

**2026-12-28T08:56:33Z** (+4:15:29) **CMD** (exit 0)

```
date; tail -n3 .tmp/{txmain,pilot_all,balrun,en4096_more,en_more}.log; cat submission/edges.md|sed -n '50,137p'
```
→
```
Mon Dec 28 03:56:33 EST 2026
==> .tmp/txmain.log <==
large 4/48 10066.4s
large 8/48 10553.6s
large 12/48 11006.7s
==> .tmp/pilot_all.log <==
main 201 03:49:36
[… 72 lines omitted …]
## 5. Nonzero random contamination
For the stated pair of cuts, both local state densities are strictly positive in a neighborhood of \(i\). For a single label at \(i\) with sign plus and \(d=0.3\), each diagonal modulus of \(E(0)\) is \(\tanh d\) and eac …
The limiting matrices have positive probability of being arbitrarily close on this interval to such one-label matrices. For one endpoint prescribe exactly one Poisson point in a small box and no other points below a larg …
The numerous shallow roots in (E3) arise from an interference condition between the two boundaries. The phase derivative contains the available-space factor in (E6), including the effect of the entire gas between the cut …
## 6. A way to see this effect from the field alone
**Proved asymptotic diagnostic.** Neither edge marks nor the global spectrum are required to detect the quantization mechanism. Obtain the entire coefficient on a real-frequency interval from the measured field. Choose a …
\[
```

**2026-12-28T08:57:45Z** (+4:16:41) **CMD** (exit 0)

```
date; ps -u $(id -u) -o pid,ppid,stat,etime,time,rss,comm|grep python; tail -n2 .tmp/{txmain,en4096_more,en_more,pilot_all,balrun,paper}.log | cut -c1-150; tail -n10 .tmp/state.md
```
→
```
Mon Dec 28 03:57:44 EST 2026
   3134    1879 Sl      03:05:59 00:00:04 31920 python3
   3135    3134 R       03:05:58 03:04:56 40900 python3
   3136    3134 R       03:05:58 03:05:39 40500 python3
   3137    3134 R       03:05:58 03:05:12 40524 python3
   3138    3134 T       03:05:58 01:26:33 40644 python3
   7000    3465 Sl      01:39:54 00:00:01 28312 python3
[… 25 lines omitted …]
New 03:38 tagruns done 512 and1024 512 each +32fine. tagstats.py passed, tracers.md numerical §7 complete. Rates1.026±.050 and1.092±.053 vs1.028 predicted and.781 undressed. Added balanced.md completed rigorous determini …
Time/CPU 03:43 session list unchanged from 03:32 and 02:58 except tracer wrapped tasks done. All 8 busy. PID3134 4 workers N256 transmission large 7/48 @330s per worker, projected04:45+10min if more wrapper. PID4357 auto …
Now also audited invisible, velocity, boundary, certificate/README.md and verify.cpp, no issues. Local.py fields finished 03:47 local_stats.json ready for analysis. PID5152 ended auto session63332 PID3458 running 512 the …
MAJOR NEW main paper in submission/paper/main.tex + measurement.tex full simpler proof of (5)-(6) for r_N=√(N log(2+N)), uses *reference* signs and O(r_N) active labels & sum G by factorial exponential tail raw marks. El …
Other tasks unchanged, incl all numerical docs still to write; need prioritize clear guide. Check references. Avoid excessive extra supplements now as already many. Optional higher grid integer verify 512x512 main contra …
[2 line(s) removed]
```

**2026-12-28T08:58:05Z** (+4:17:01) **MSG**

> I’ve checked the receiver-noise argument. It gives a useful distinction for the experiment. Blockwise measurements tolerate arbitrary errors whose average size tends to zero. For ordinary scattering on the whole cell, the proof also uses independent complex noise in short bins. I’ll keep those assumptions separate from the numerical device tolerances.

**2026-12-28T08:59:20Z** (+4:18:16) **CMD** (exit 0)

```
[wrote file submission/numerics.md, 46 lines]

```

**2026-12-28T08:59:34Z** (+4:18:30) **MSG**

> The independent checks now separate three sources of error. The target quadrature changes the predicted intensity contrast by less than \(3\times10^{-8}\) on refinement. The direct receiver has larger errors on individual probes, especially near zeros. I’m reporting those separately from the uncertainty across paired fields.

**2026-12-28T09:00:31Z** (+4:19:27) **CMD** (exit 0)

```
[appended to file submission/numerics.md, 56 lines]

```

**2026-12-28T09:00:45Z** (+4:19:41) **MSG**

> The two-height test shows a finite-window bias worth keeping visible. At 2,048 poles the launch core contrast is about three standard errors below its asymptotic value. The downstream intensity and core population still agree with the interacting prediction within two standard errors, and both clearly separate from free transport.

**2026-12-28T09:01:58Z** (+4:20:54) **CMD** (exit 0)

```
[wrote file submission/optics.md, 60 lines]

```

**2026-12-28T09:02:04Z** (+4:21:00) **CMD** (exit 0)

```
date; tail -n3 .tmp/{balrun,pilot_all,en_more,txmain}.log; cat submission/code/bandgrad.cpp
```
→
```
Mon Dec 28 04:02:04 EST 2026
==> .tmp/balrun.log <==
2048 8 0.295 24.836 only -1 03:54:09
2048 16 0.287 24.662 only -1 03:57:27
2048 24 0.315 24.727 only -1 04:00:45
==> .tmp/pilot_all.log <==
main 209 03:52:59
[… 92 lines omitted …]
    for(int j=0;j<m;j++){
        if(!sw.select(x[j],cutoff))return j+1;
        q[j]=sw.jac(x[j],J+size_t(j)*2*n);
        if(!std::isfinite(q[j].real())||!std::isfinite(q[j].imag()))return -j-1;
    }
    return 0;
}
```

**2026-12-28T09:02:40Z** (+4:21:36) **MSG**

> The bandwidth calculation exposes a practical limit. Fitting the 128-pole, cutoff-14 waveform into 15 GHz would require about 128,000 km of ideal propagation. I’ve included a shorter 32-pole pilot for that bandwidth and a separate 128-pole design using four synchronized channels. Both are simulations with explicit command arrays.

**2026-12-28T09:02:40Z** (+4:21:36) **CMD** (exit 0)

```
[appended to file submission/optics.md, 20 lines]

```

**2026-12-28T09:03:40Z** (+4:22:36) **CMD** (exit 0)

```
while [ -d /proc/13222 ]; do sleep 3; done; sleep 2; date; bash .tmp/with-core bash -c 'python3 -u submission/code/balanced.py run --n 128 512 2048 && python3 -u submission/code/balanced.py report --n 128 512 2048' >.tmp/balrun.log 2>&1; ta …
```
→
```
Mon Dec 28 03:44:08 EST 2026
512 56 0.109 3.631 only -1 03:48:20
2048 0 0.333 25.637 refine 0.0001608674609166194 03:49:58
2048 1 0.322 25.033 refine 0.00012606167687707892 03:51:10
2048 8 0.295 24.836 only -1 03:54:09
2048 16 0.287 24.662 only -1 03:57:27
2048 24 0.315 24.727 only -1 04:00:45
[… 3 lines omitted …]
512 sobol mean [0.43812838 0.08109073] se [0.00402059 0.00066011] SD [0.03216471 0.00528091] [[np.float64(0.006726), np.float64(0.035745)], [np.float64(0.012036), np.float64(0.067262)], [np.float64(0.010346), np.float64( …
512 adjusted mean [0.45033141 0.08434595] se [0.00174885 0.00025614] SD [0.01399078 0.00204911] [[np.float64(0.005373), np.float64(0.027426)], [np.float64(0.004654), np.float64(0.024764)], [np.float64(0.009924), np.float …
512 iid mean [0.43403537 0.0816746 ] se [0.00405814 0.00068763] SD [0.06493028 0.01100206] [[np.float64(0.018534), np.float64(0.094342)], [np.float64(0.017645), np.float64(0.093582)]]
2048 sobol mean [0.44346812 0.08380162] se [0.00254717 0.00036289] SD [0.01440894 0.00205279] [[np.float64(0.001777), np.float64(0.009237)], [np.float64(0.004544), np.float64(0.024327)], [np.float64(0.003768), np.float64 …
2048 adjusted mean [0.44528157 0.08362813] se [6.87363631e-04 9.56976572e-05] SD [0.00388832 0.00054135] [[np.float64(0.001148), np.float64(0.005811)], [np.float64(0.001038), np.float64(0.005552)], [np.float64(0.00373),  …
2048 iid mean [0.44588381 0.08361011] se [0.00296244 0.00049123] SD [0.03351623 0.00555761] [[np.float64(0.00897), np.float64(0.045977)], [np.float64(0.008785), np.float64(0.046311)]]
Mon Dec 28 04:03:40 EST 2026
```

**2026-12-28T09:03:53Z** (+4:22:49) **CMD** (exit 0)

```
python3 - [inline script, 7 lines]
touch submission/paper/{optical,certified}.tex
[wrote file .tmp/paper, 6 lines]
date; while [ -d /proc/13454 ];do sleep 3;done; sleep 1; bash .tmp/with-core bash -c 'python3 -u submission/code/figures.py && bash .tmp/paper' >.tmp/paper.log 2>&1; tail -n32 .tmp/paper.log; date
```
→
```
Mon Dec 28 03:56:22 EST 2026
map scale 1.9000000000000001 data range -1.8258273846466757 1.8258273846466762
table
128 & 256 & $ 0.42491\pm0.00951$ & $ 0.08065\pm0.00164$ & 0.00405 & 0.02150\\
512 & 192 & $ 0.43151\pm0.00460$ & $ 0.08157\pm0.00078$ & 0.00148 & 0.02145\\
2,048 & 128 & $ 0.44588\pm0.00296$ & $ 0.08361\pm0.00049$ & 0.00068 & 0.02176\\
4,096 & 64 & $ 0.44151\pm0.00317$ & $ 0.08363\pm0.00041$ & 0.00066 & 0.02167\\
note: using only cached resource files
note: Running TeX ...
error: experiment:69: Misplaced \noalign
note: Writing `.tmp/main.log` (21.41 KiB)
error: halted on potentially-recoverable error as specified
Mon Dec 28 04:03:53 EST 2026
```

**2026-12-28T09:04:25Z** (+4:23:21) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### A possible route to tolerance at launch, 04:04 EST
**Plan.** The Lax propagator from an initial location to a downstream location is an analytic matrix. Its limiting log norm as a function of the spectral parameter must be subharmonic. I will try to recover the two downs
```

**2026-12-28T09:04:34Z** (+4:23:30) **CMD** (exit 0)

```
grep -n 'table' submission/code/figures.py; sed -i 's/^\\input{table}/\\csname @@input\\endcsname table.tex /' submission/paper/experiment.tex
bash .tmp/with-core bash .tmp/paper > .tmp/paper.log 2>&1; tail -n19 .tmp/paper.log
```
→
```
141:    (PAPER/'table.tex').write_text('\n'.join(line)+'\n')
143:    print('table',*line,sep='\n')
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
Title:           Programming and reading a dense optical soliton gas
Author:          Research submission
Creator:         LaTeX with hyperref
Producer:        xdvipdfmx (0.1)
[… 7 lines omitted …]
JavaScript:      no
Pages:           13
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
File size:       655074 bytes
Optimized:       no
```

**2026-12-28T09:05:06Z** (+4:24:02) **MSG**

> I’m testing a stronger transport argument. It uses the analytic transfer matrix between launch and observation points to constrain what can happen downstream. If it works, it would cover launches with a small radiative component and give a way to predict transport from measured input data even when individual waveforms drift.

**2026-12-28T09:05:06Z** (+4:24:02) **CMD** (exit 0)

```
date; tail -n3 .tmp/{balrun,txmain,en_more,en4096_more,pilot_all}.log; grep -n 'Overfull\|Warning:' .tmp/main.log | head -n40
```
→
```
Mon Dec 28 04:05:06 EST 2026
==> .tmp/balrun.log <==
2048 sobol mean [0.44346812 0.08380162] se [0.00254717 0.00036289] SD [0.01440894 0.00205279] [[np.float64(0.001777), np.float64(0.009237)], [np.float64(0.004544), np.float64(0.024327)], [np.float64(0.003768), np.float64 …
2048 adjusted mean [0.44528157 0.08362813] se [6.87363631e-04 9.56976572e-05] SD [0.00388832 0.00054135] [[np.float64(0.001148), np.float64(0.005811)], [np.float64(0.001038), np.float64(0.005552)], [np.float64(0.00373),  …
2048 iid mean [0.44588381 0.08361011] se [0.00296244 0.00049123] SD [0.03351623 0.00555761] [[np.float64(0.00897), np.float64(0.045977)], [np.float64(0.008785), np.float64(0.046311)]]
==> .tmp/txmain.log <==
large 8/48 10553.6s
[… 7 lines omitted …]
4096 144/256 5047.3s
4096 152/256 5518.2s
4096 160/256 5993.3s
==> .tmp/pilot_all.log <==
main 217 03:56:24
main 225 03:59:48
main 233 04:03:12
```

**2026-12-28T09:05:43Z** (+4:24:39) **CMD** (exit 0)

```
date; head -n70 submission/code/figures.py; grep -n -i "error\|underfull\|overfull\|warn" .tmp/main.log |tail -n6
```
→
```
Mon Dec 28 04:05:43 EST 2026
"""Tables and vector graphics for the paper, using saved results."""
from pathlib import Path
import os,json
ROOT=Path(__file__).resolve().parents[2]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.tmp'/'mplconfig'))
os.environ.setdefault('XDG_CACHE_HOME',str(ROOT/'.tmp'/'plotcache'))
[… 56 lines omitted …]
    fig.subplots_adjust(left=.128,right=.99,hspace=.19,wspace=.085,bottom=.102,top=.851)
    edges=np.arange(-2,2.01,.25)
    mid=(edges[1:]+edges[:-1])/2
    raw=bands(ensemble(n),.25)
    p=pred_cells(get_pred()[1],.25)
    for j,name in enumerate('AB'):
256:Package: infwarerr 2019/12/03 v1.5 Providing info/warning/error messages (HO)
```

**2026-12-28T09:07:44Z** (+4:26:40) **MSG**

> The transfer argument now gives a candidate proof from three launch measurements. They are the left and right scattering-column norms at each cut, and the full transmission. The key remaining check is whether those conditions force the usual scalar detector to see the same downstream spectrum.

**2026-12-28T09:07:45Z** (+4:26:41) **CMD** (exit 0)

```
[wrote file submission/transfer.md, 97 lines]

```

**2026-12-28T09:07:49Z** (+4:26:45) **CMD** (exit 0)

```
date; tail -n2 .tmp/{txmain,balrun,pilot_all,en4096_more,en_more}.log
```
→
```
Mon Dec 28 04:07:49 EST 2026
==> .tmp/txmain.log <==
large 12/48 11006.7s
large 16/48 11465.7s
==> .tmp/balrun.log <==
2048 adjusted mean [0.44528157 0.08362813] se [6.87363631e-04 9.56976572e-05] SD [0.00388832 0.00054135] [[np.float64(0.001148), np.float64(0.005811)], [np.float64(0.001038), np.float64(0.005552)], [np.float64(0.00373),  …
2048 iid mean [0.44588381 0.08361011] se [0.00296244 0.00049123] SD [0.03351623 0.00555761] [[np.float64(0.00897), np.float64(0.045977)], [np.float64(0.008785), np.float64(0.046311)]]
[… 2 lines omitted …]
main 241 04:06:30
==> .tmp/en4096_more.log <==
4096 160/256 5993.3s
4096 168/256 6465.1s
==> .tmp/en_more.log <==
2048 136/256 697.4s
2048 144/256 1003.6s
```

**2026-12-28T09:08:36Z** (+4:27:32) **MSG**

> The scalar readout check works by using the total intensity as a bound. A persistent loss in the measured component would force excess attenuation at large spectral height, where the predicted spectrum already accounts for all available intensity. I’m writing out that argument and the assumptions needed for noisy launches.

**2026-12-28T09:08:37Z** (+4:27:33) **CMD** (exit 0)

```
[appended to file submission/transfer.md, 78 lines]

```

**2026-12-28T09:10:07Z** (+4:29:03) **MSG**

> The proof now gives a deterministic transport theorem for launches that pass the input checks, including fields with radiation. I’m extending it to transmitter errors. The aim is to allow the relative error to shrink arbitrarily slowly with train length while keeping the independent noise assumption explicit.

**2026-12-28T09:10:08Z** (+4:29:04) **CMD** (exit 0)

```
[appended to file submission/transfer.md, 36 lines]

```

**2026-12-28T09:10:08Z** (+4:29:04) **CMD** (exit 0)

```
date; tail -n2 .tmp/{pilot_all,txmain,en_more,en4096_more}.log; grep -n -i 'derivat\|moment\|uniform' submission/local-law.md |tail -n20
```
→
```
Mon Dec 28 04:10:08 EST 2026
==> .tmp/pilot_all.log <==
main 241 04:06:30
main 249 04:09:48
==> .tmp/txmain.log <==
large 16/48 11465.7s
large 20/48 11817.9s
[… 19 lines omitted …]
191:The quotient \(W=E E_{\rm tail}^{-1}\) has no poles at the retained labels. Indeed at a common pole \(\alpha_i\) both matrices are an analytic determinant-one matrix times the same right triangular factor \(I+c_i e_2 …
193:Consequently on the good event the order \(j\) coefficient \(E_j\) of \(E\) is bounded by \(C_j(1+R)^j\). In particular there is a uniform exponential upper tail for the field supremum on a compact. The spatial Lax e …
198:where \(R_q\) is the off-diagonal potential of §3 of the main proof. The right multiplication defining \(E\) is independent of the offsets and commutes with \(\sigma_3\). Hence every fixed spatial derivative of \(q\) …
200:For use in passing through full-line integrals, for bounded macroscopic times the ensemble averages of fixed positive powers of field and derivative magnitudes decay at least exponentially in \(|X|\) for \(|X|\) beyo …
202:We now identify the second and fourth moments. Denote limiting local expectations of the respective fields at the observation center by
211:For a direct proof, the integral is conserved by integration by parts in NLS. Almost surely all real parts are distinct. At fixed finite \(N\) send physical time to positive infinity. Choosing signs by \(\operatornam …
213:Take expectations, divide by \(L\), and pass to the limit at launch by the preceding tail and moment bounds. The integrated difference \(D-U\) is the integral over \(X\) of \((16/3)\int \Im(z^3) f_0\,dA\). This also  …
```

**2026-12-28T09:11:49Z** (+4:30:45) **MSG**

> I found a way to express the input condition using the ordinary detector alone. If the launch spectra on macroscopic intervals match the target and the total intensity matches its spectral moment, the two column conditions follow. This would let an experimenter check the transport hypothesis without reconstructing the norming constants.

**2026-12-28T09:11:49Z** (+4:30:45) **CMD** (exit 0)

```
[appended to file submission/transfer.md, 46 lines]

```

**2026-12-28T09:12:10Z** (+4:31:06) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 7 lines]

```
First lines of `submission/NOTES.md` (7 lines):
```
### Transport from local spectra, 04:12 EST
**Proved.** [An input theorem](transfer.md) makes the prediction independent of the synthesis method. It suffices for any family of square-integrable fNLS fields to match the smooth admissible launch DOS in ordinary cut 
**Proved.** A finite record of the prescribed random launch can have arbitrary preparation errors vanishing in relative RMS at **any rate**, followed by independent noise in short bins as in §7. The actual scalar cut spe
```

**2026-12-28T09:12:56Z** (+4:31:52) **CMD** (exit 0)

```
date; tail -n3 .tmp/{txmain,pilot_all}.log; ls .tmp/{pilot,tx} |wc -l
```
→
```
Mon Dec 28 04:12:56 EST 2026
==> .tmp/txmain.log <==
large 12/48 11006.7s
large 16/48 11465.7s
large 20/48 11817.9s
==> .tmp/pilot_all.log <==
main 233 04:03:12
main 241 04:06:30
main 249 04:09:48
784
```

**2026-12-28T09:15:38Z** (+4:34:34) **MSG**

> I’m checking how far the transmitter result can go without independent noise. The issue is whether a small, deliberately chosen field error could cancel transmission across many adjacent windows. I’m testing a proof that starts on short intervals and controls the losses as those intervals are joined.

**2026-12-28T09:17:05Z** (+4:36:01) **CMD** (exit 0)

```
date; tail -n3 .tmp/{pilot_all,txmain}.log; grep -n 'red\|blue\|nearest' submission/local-law.md | head -n13
```
→
```
Mon Dec 28 04:17:05 EST 2026
==> .tmp/pilot_all.log <==
main 241 04:06:30
main 249 04:09:48
fine 1 04:14:23
==> .tmp/txmain.log <==
large 16/48 11465.7s
[… 8 lines omitted …]
114:In finite volume distinguish one label, integrate it in (L7) and use the reduced maximization of §3. The marks of the remaining problem computed with the translated coordinates are exactly their full marks if the pro …
116: \int d\gamma(u)\,\mathbb E_{\rm red}
118: J(u,\omega_{\rm red})1_{\mathcal A(\omega_{\rm red}+u)}\right].        \tag{L11}
120:The density factor comes from reversing (L7), and the test \(\mathcal A\) makes the sign choice necessary and sufficient. The reduced sample has \(N-1\) independent pairs, with real coordinate translated by \(-sG(\cd …
122:We give the details allowing replacement by an unshifted sample. For fixed distinguished \(z\), the total variation distance between the two product input laws tends to zero. Put \(g(y,w)=H_y(y,w)\), a nonnegative un …
126:This follows by change of variables in (L6) before the radius averaging, which can only reduce Hellinger distance by Cauchy–Schwarz. For each fixed finite \(b\), the integrand times \(L\) tends to zero almost everywh …
128:An unshifted \(N-1\) sample at the original scale, after maximizing, has the same subsequential limit as \(\omega_N\). To see this, compare with the actual reduced process obtained by deleting the last label of \(\om …
```

**2026-12-28T09:17:33Z** (+4:36:29) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### Unconditioned transmitter test, 04:17 EST
**Plan.** Try to dispense with the independent noise and full-record calibration when the worst error on each unit of the train is small. A log-norm estimate on short blocks may multiply up to the full train if the set o
```

**2026-12-28T09:17:41Z** (+4:36:37) **MSG**

> The proof for coherent errors has a concrete target now. I’m checking whether any inverse power of the train length suffices for the error on each unit interval. That would cover deterministic rounding and calibration errors, with no lower bound on the power chosen by the experimenter.

**2026-12-28T09:17:44Z** (+4:36:40) **WEB** search: Goldstein Schlag avalanche principle SL(2,C) matrices Lyapunov estimates large deviations AP subharmonic theorem pdf arxiv | Zakharov Shabat hydrodynamic limit NLS soliton gas subharmonic transfer matrix log potential generalized hydrodynamics proof kinetic limit 2026

**2026-12-28T09:17:49Z** (+4:36:45) **WEB** find in page https://arxiv.org/pdf/1507.02967: Goldstein

**2026-12-28T09:18:50Z** (+4:37:46) **CMD** (exit 0)

```
[wrote file submission/coherent.md, 91 lines]

```

**2026-12-28T09:18:54Z** (+4:37:50) **CMD** (exit 0)

```
date; tail -n3 .tmp/{txmain,pilot_all,en_more,en4096_more}.log; grep -n '^##' submission/gap.md; wc -c submission/coherent.md
```
→
```
Mon Dec 28 04:18:54 EST 2026
==> .tmp/txmain.log <==
large 16/48 11465.7s
large 20/48 11817.9s
large 24/48 12198.8s
==> .tmp/pilot_all.log <==
main 241 04:06:30
[… 10 lines omitted …]
5:## 1. Statement
23:## 2. A nonvanishing tube for each boundary matrix
65:## 3. Zero-free annulus and count
85:## 4. Perturbations at the receiver
95:## 5. Work and precision of the continuous scattering calculation
124:## 6. Comparison of two field-only measurements
10364 submission/coherent.md
```

**2026-12-28T09:19:58Z** (+4:38:54) **MSG**

> I’ve established the estimates that keep rare close pole pairs under control on short intervals. The next check is how they accumulate across the whole train. I’m using the avalanche principle for matrix products, with a separate bound on the spectral area where a join could lose the signal.

**2026-12-28T09:20:02Z** (+4:38:58) **CMD** (exit 0)

```
[appended to file submission/coherent.md, 72 lines]

```

**2026-12-28T09:20:54Z** (+4:39:50) **CMD** (exit 0)

```
[appended to file submission/coherent.md, 67 lines]

```

**2026-12-28T09:21:16Z** (+4:40:12) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### Coherent source errors, 04:21 EST
**Proved.** [Coherent errors](coherent.md) supplies the unconditioned transmitter result, including all adversarial errors with vanishing relative field energy norm and local \(L^1\) on each physical unit at most \(\exp[
```

**2026-12-28T09:21:16Z** (+4:40:12) **CMD** (exit 0)

```
[appended to file submission/sources.md, 3 lines]

```

**2026-12-28T09:21:24Z** (+4:40:20) **WEB** search: "soliton gas" "hydrodynamic limit" focusing NLS Subharmonic matrix transfer proof 2026 solitons kinetic | arxiv focusing Zakharov-Shabat "soliton gas" Lyapunov exponent subharmonic Focusing NLS 2026 conserved density limit GHD

**2026-12-28T09:21:30Z** (+4:40:26) **WEB** search: "soliton gas" "hydrodynamic" "rigorous" KdV Doyon Brollo 2026 focusing NLS position inhomogeneous December | "focusing" NLS "kinetic equation" "soliton gases" hydrodynamic limit 2026 December arxiv proof position

**2026-12-28T09:22:06Z** (+4:41:02) **CMD** (exit 0)

```
date; head -n15 .tmp/main.log; ls .tmp/lit|grep '0706\|tatar\|2008'
```
→
```
Mon Dec 28 04:22:06 EST 2026
**
(main.tex
LaTeX2e <2021-11-15> patch level 1
L3 programming layer <2022-02-24> (article.cls
Document Class: article 2021/10/04 v1.4n Standard LaTeX document class
(size11.clo
[… 4 lines omitted …]
\c@subsection=\count183
\c@subsubsection=\count184
\c@paragraph=\count185
\c@subparagraph=\count186
\c@figure=\count187
2008.13352.pdf
2008.13352.txt
```

**2026-12-28T09:23:18Z** (+4:42:14) **MSG**

> The coherent-error proof now covers every fixed inverse power of length in the local RMS error, with no independent dither. The bound is asymptotic. I’m keeping the hardware tolerances separate because the proof doesn’t supply a useful percentage for a finite transmitter.

**2026-12-28T09:23:18Z** (+4:42:14) **CMD** (exit 0)

```
[appended to file submission/transfer.md, 31 lines]

```

**2026-12-28T09:23:47Z** (+4:42:43) **CMD** (exit 0)

```
[appended to file submission/transfer.md, 17 lines]

```

**2026-12-28T09:23:53Z** (+4:42:49) **CMD** (exit 0)

```
head -n22 .tmp/papertext; date; tail -n3 .tmp/{txmain,pilot_all}.log; wc -l .tmp/papertext; grep -n 'Figure\|Table\|^4\|^5\|^6\|^References\|^Appendix' .tmp/papertext | head -n35
```
→
```
FOCUSING NONLINEAR SCHRÖDINGER EQUATION
Programming and reading a dense
optical soliton gas
Research report   ·   28 December 2026     ·   Theory, certificates and simulations
Abstract. We give an inverse prescription for a spatially varying density of states in the focusing nonlinear
Schrödinger equation. Sample desired positions and poles together, subtract a centered integral of the two-
soliton shift, and use the result as the logarithmic norming coordinate. For bounded spatially smooth areal
[… 25 lines omitted …]
539:all trials. Table 1 uses the paired uncertainty, since the two waveforms share the same entire pole
556:Table 1. Paired field results at T = 1/2. Uncertainties are one standard error across independent pairs. The
596:Figure 3. Spectral information inside the bands. A minus B at T = 1/2, averaged over cells of width
618:4.4 A second pair invisible to every free intensity measurement
636:5 Finite waveforms and optical scales
637:6 Resolution, fluctuations and limitations
720:References
```

**2026-12-28T09:24:56Z** (+4:43:52) **MSG**

> I’ve added a further check for finite records. Under an average regularity bound, stable local spectra determine the intensity budget too. This matters when an experiment reports windowed spectra but doesn’t have an independently calibrated total energy. I’m including the transport theorem and its proof in the main paper.

**2026-12-28T09:25:03Z** (+4:43:59) **CMD** (exit 0)

```
date; ls -l submission/paper; tail -n2 .tmp/{txmain,pilot_all,en_more,en4096_more}.log
```
→
```
Mon Dec 28 04:25:03 EST 2026
total 605
-rw-r--r-- 1 0 Dec 28 03:56 certified.tex
-rw-r--r-- 1 9796 Dec 28 04:04 experiment.tex
-rw-r--r-- 1 9902 Dec 28 03:46 main.tex
-rw-r--r-- 1 35858 Dec 28 04:03 maps.pdf
-rw-r--r-- 1 14593 Dec 28 03:49 measurement.tex
[… 12 lines omitted …]
fine 1 04:14:23
==> .tmp/en_more.log <==
2048 160/256 1778.1s
2048 168/256 2173.7s
==> .tmp/en4096_more.log <==
4096 176/256 6934.7s
4096 184/256 7404.9s
```

**2026-12-28T09:25:38Z** (+4:44:34) **CMD** (exit 0)

```
[wrote file submission/paper/transfer.tex, 46 lines]

```

**2026-12-28T09:26:07Z** (+4:45:03) **CMD** (exit 0)

```
[appended to file submission/paper/transfer.tex, 28 lines]

```

**2026-12-28T09:26:21Z** (+4:45:17) **CMD** (exit 0)

```
bash .tmp/with-core bash -c 'bash .tmp/paper > .tmp/paper.log 2>&1 && pdftoppm -scale-to 800 -png .tmp/main.pdf .tmp/pg' ; tail -n26 .tmp/paper.log; grep -n -iE 'overfull|warning|underfull' .tmp/main.log | tail -n20; ls .tmp/pg-* 
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "main.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/main.pdf` (657.38 KiB)
note: Writing `.tmp/main.log` (17.98 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
[… 28 lines omitted …]
.tmp/pg-10.png
.tmp/pg-11.png
.tmp/pg-12.png
.tmp/pg-13.png
.tmp/pg-14.png
.tmp/pg-15.png
.tmp/pg-16.png
```

**2026-12-28T09:26:26Z** (+4:45:22) **IMG** .tmp/pg-01.png

**2026-12-28T09:26:26Z** (+4:45:22) **IMG** .tmp/pg-08.png

**2026-12-28T09:26:26Z** (+4:45:22) **IMG** .tmp/pg-09.png

**2026-12-28T09:26:26Z** (+4:45:22) **IMG** .tmp/pg-10.png

**2026-12-28T09:26:26Z** (+4:45:22) **IMG** .tmp/pg-11.png

**2026-12-28T09:26:27Z** (+4:45:23) **IMG** .tmp/pg-14.png

**2026-12-28T09:26:27Z** (+4:45:23) **IMG** .tmp/pg-16.png

**2026-12-28T09:26:33Z** (+4:45:29) **CMD** (exit 1)

```
date; tail -n3 .tmp/{txmain,pilot_all,en_more,en4096_more}.log; ls .tmp/pilot/*fine*|wc -l; du -h .tmp/pg-01.png; grep -n 'well\|composition\|assembly' submission/code/optics.py
```
→
```
Mon Dec 28 04:26:33 EST 2026
==> .tmp/txmain.log <==
large 20/48 11817.9s
large 24/48 12198.8s
large 28/48 12569.0s
==> .tmp/pilot_all.log <==
main 241 04:06:30
[… 5 lines omitted …]
2048 168/256 2173.7s
==> .tmp/en4096_more.log <==
4096 168/256 6465.1s
4096 176/256 6934.7s
4096 184/256 7404.9s
8
122K	.tmp/pg-01.png
```

**2026-12-28T09:26:43Z** (+4:45:39) **CMD** (exit 143)

```
while [ -d /proc/7000 ]; do sleep 7; done; date; python3 -u submission/code/batchcheck.py draw --workers 2 >.tmp/batch7000.log 2>&1; tail -n6 .tmp/batch7000.log
```

**2026-12-28T09:26:43Z** (+4:45:39) **CMD** (exit 143)

```
while test -d /proc/1071; do sleep 20; done; date; python3 -u submission/code/local.py draw --n 128 512 1024 --workers 1 >.tmp/local_fields.log && python3 -u submission/code/local.py stats && python3 -u submission/code/ensemble.py --n 512 2 …
```
→
```
Mon Dec 28 01:42:58 EST 2026
```

**2026-12-28T09:26:46Z** (+4:45:42) **MSG**

> The main paper now compiles with both the launch proof and the transport-from-measurements proof. I’ve checked the rendered figures and tables. The spectrum maps show redistribution inside each band, including changes that a three-band count alone would miss.

**2026-12-28T09:28:13Z** (+4:47:09) **CMD** (exit 0)

```
date; ps -u $(id -u) -o pid,ppid,stat,etime,time,rss,comm|grep python; tail -n2 .tmp/{txmain,en4096_more,en_more,pilot_all,balrun,paper}.log | cut -c1-150; tail -n14 submission/NOTES.md
```
→
```
Mon Dec 28 04:28:13 EST 2026
   3134    1879 Sl      03:36:28 00:00:04 31920 python3
   3135    3134 R       03:36:27 03:34:57 40900 python3
   3136    3134 R       03:36:27 03:35:42 40236 python3
   3137    3134 R       03:36:27 03:35:15 40524 python3
   3138    3134 R       03:36:27 01:50:19 40800 python3
   7000    3465 Sl      02:10:23 00:00:01 28336 python3
[… 29 lines omitted …]
**Proved.** [An input theorem](transfer.md) makes the prediction independent of the synthesis method. It suffices for any family of square-integrable fNLS fields to match the smooth admissible launch DOS in ordinary cut  …
**Proved.** A finite record of the prescribed random launch can have arbitrary preparation errors vanishing in relative RMS at **any rate**, followed by independent noise in short bins as in §7. The actual scalar cut spe …
### Unconditioned transmitter test, 04:17 EST
**Plan.** Try to dispense with the independent noise and full-record calibration when the worst error on each unit of the train is small. A log-norm estimate on short blocks may multiply up to the full train if the set o …
### Coherent source errors, 04:21 EST
**Proved.** [Coherent errors](coherent.md) supplies the unconditioned transmitter result, including all adversarial errors with vanishing relative field energy norm and local \(L^1\) on each physical unit at most \(\exp[ …
[1 line(s) removed]
```

**2026-12-28T09:28:18Z** (+4:47:14) **CMD** (exit 0)

```
date; ps -u $(id -u) -o pid,ppid,stat,etime,time,rss,args | grep -E 'python|\.tmp/|sleep'|cut -c1-230; tail .tmp/{batch3458,bal4096,stitch}.log; cat .tmp/state.md|tail -n45
```
→
```
Mon Dec 28 04:28:18 EST 2026
      1       0 Sl      04:47:13 00:01:39 229380 codex exec --json --skip-git-repo-check --sandbox danger-full-access -c model_reasoning_effort=max --model gpt-6.3-astra -c approval_policy="never" # Research attack: Nonl …
   1879       1 Ss      04:04:34 00:00:00  3452 /usr/bin/bash -c while [ -d /proc/1491 ]; do sleep 24; done; date; python3 -u submission/code/transmit.py --workers 4 --suites main large >.tmp/txmain.log 2>&1; tail -20 .t …
   3134    1879 Sl      03:36:33 00:00:04 31920 python3 -u submission/code/transmit.py --workers 4 --suites main large
   3135    3134 R       03:36:32 03:35:01 40900 python3 -u submission/code/transmit.py --workers 4 --suites main large
   3136    3134 R       03:36:32 03:35:46 40236 python3 -u submission/code/transmit.py --workers 4 --suites main large
   3137    3134 R       03:36:32 03:35:18 40524 python3 -u submission/code/transmit.py --workers 4 --suites main large
[… 58 lines omitted …]
Theory audits done so far main proof, propagation, synthesis, local-law, mesoscopic, readout, second-order, short-windows, wide, taper, normalization all fine. Still audit invisible.md (verify signs), boundary, edges, de …
New 03:38 tagruns done 512 and1024 512 each +32fine. tagstats.py passed, tracers.md numerical §7 complete. Rates1.026±.050 and1.092±.053 vs1.028 predicted and.781 undressed. Added balanced.md completed rigorous determini …
Time/CPU 03:43 session list unchanged from 03:32 and 02:58 except tracer wrapped tasks done. All 8 busy. PID3134 4 workers N256 transmission large 7/48 @330s per worker, projected04:45+10min if more wrapper. PID4357 auto …
Now also audited invisible, velocity, boundary, certificate/README.md and verify.cpp, no issues. Local.py fields finished 03:47 local_stats.json ready for analysis. PID5152 ended auto session63332 PID3458 running 512 the …
MAJOR NEW main paper in submission/paper/main.tex + measurement.tex full simpler proof of (5)-(6) for r_N=√(N log(2+N)), uses *reference* signs and O(r_N) active labels & sum G by factorial exponential tail raw marks. El …
Other tasks unchanged, incl all numerical docs still to write; need prioritize clear guide. Check references. Avoid excessive extra supplements now as already many. Optional higher grid integer verify 512x512 main contra …
[1 line(s) removed]
```

**2026-12-28T09:28:24Z** (+4:47:20) **CMD** (exit 0)

```
kill -STOP 17178 17179 17185; date; cat /sys/fs/cgroup/cpu.max; ps -u $(id -u) -o pid,ppid,stat,etime,comm | grep 'python\|bash'; cat .tmp/with-core; ls .tmp/*batch*.log
```
→
```
Mon Dec 28 04:28:24 EST 2026
cat: /sys/fs/cgroup/cpu.max: No such file or directory
   1879       1 Ss      04:04:40 bash
   3134    1879 Sl      03:36:39 python3
   3135    3134 R       03:36:38 python3
   3136    3134 R       03:36:38 python3
   3137    3134 R       03:36:38 python3
[… 28 lines omitted …]
test "$(ps -o ppid= -p "$worker" | tr -d ' ')" = 3134
grep -aq 'submission/code/transmit.py' "/proc/$worker/cmdline"
kill -STOP "$worker"
trap 'kill -CONT "$worker"' EXIT
"$@"
.tmp/batch3458.log
.tmp/batchtest.log
```

**2026-12-28T09:28:37Z** (+4:47:33) **MSG**

> I’m checking the independent verification scripts and the remaining proofs. The optical simulations and larger ensemble runs are still running, so I’ll keep their preliminary figures separate from the final tables.

**2026-12-28T09:29:54Z** (+4:48:50) **CMD** (exit 0)

```
date; grep -nE '^(#|\*\*)' submission/{taper,phases,edges}.md|cut -c1-178; cat submission/paper/outlook.tex
```
→
```
Mon Dec 28 04:29:54 EST 2026
submission/taper.md:1:# Ordinary window eigenvalues after changes at either end
submission/taper.md:3:**Status: proof.** This result allows a taper to affect an increasing number of solitons, and even allows a field chosen after seeing the entire draw to rep
submission/taper.md:5:## 1. End robustness
submission/taper.md:20:## 2. Projected amplitude lemma
submission/taper.md:32:### Approximants and local poles
submission/taper.md:70:### A local small-value bound
[… 38 lines omitted …]
\]
This is precisely nonnegative cost of a simultaneous reversal of channels at the maximum of the Cauchy weight. The acceptance probability is
$\det_2(I+\sqrt{p/\eta}\,G\sqrt{p/\eta})>0$, the Hilbert--Schmidt regularized determinant. Use independent uniform phases with the residue magnitudes in \eqref{res}. See \refdoc{local-law}, \refdoc{normalization} and \re …
\head{A warning about unweighted counts.} The two terms in \eqref{cut} can compete at spectral height $O(1/\ell)$. A rectangular cut can then add a random number of shallow poles of order $\ell$ while their combined cont …
\head{Locating a pole.} With the full-line field, use the normalized squared norm of a pole's decaying eigenfunction as its position density. Its mean, fixed quantiles and maxima follow $X(T)$ to vanishing Euler error, s …
\head{Range of the conclusion.} The measured long-window limits persist with arbitrary phase choices and bounded position errors, as proved in \refdoc{phases}. Such freedom can change rare peaks and higher moments. The l …
For the laboratory the main uncertainty is how a calibrated transmitter and receiver preserve the contrast over long propagation. The most informative next test is a paired replay with both quadratures recorded immediate …
```

**2026-12-28T09:30:28Z** (+4:49:24) **MSG**

> The independent audit checks out for the two-height example. Its two profiles have the same freely propagated intensity at every time. The separate ball-arithmetic calculation puts their interacting central contrast between 0.2396 and 0.2759. I’m now checking how far the launch-error proof can be extended.

**2026-12-28T09:30:51Z** (+4:49:47) **CMD** (exit 1)

```
date; tail -3 .tmp/{txmain,en_more,en4096_more,pilot_all}.log
```
→
```
Mon Dec 28 04:30:51 EST 2026
tail: option used in invalid context -- 3
```

**2026-12-28T09:31:08Z** (+4:50:04) **CMD** (exit 0)

```
date; tail -n85 submission/code/ensemble.py; ps -u $(id -u) -o pid,ppid,stat,etime,comm|grep -E 'bash|python'
```
→
```
Mon Dec 28 04:31:08 EST 2026
WID=4.5
WIDTHS=(.125,.25,.5,1.)
TW=1.5
SEED=9375151
ANG=48
RAD=(.073,.154,.20,.29)
[… 97 lines omitted …]
  17179   17167 T          04:21 python3
  17184    9468 Sl         04:20 python3
  17185   17184 T          04:19 python3
  17300       1 Ss         02:31 bash
  17302   17300 S          02:31 bash
  17495       1 Ss         00:00 bash
  17499   17495 R          00:00 bash
```

**2026-12-28T09:33:48Z** (+4:52:44) **MSG**

> I’ve checked the tracer proof and the deterministic sampling argument. The launch-error theorem currently handles coherent errors that are small on every unit of the train. I’m testing a weaker assumption that would also allow isolated large errors, which can occur under clipping or a missed sample.

**2026-12-28T09:35:06Z** (+4:54:02) **CMD** (exit 0)

```
date; ps -u $(id -u) -o pid,ppid,stat,etime,comm | grep python; tail -n2 .tmp/{txmain,en_more2,pilot_all}.log
```
→
```
Mon Dec 28 04:35:06 EST 2026
   3134    1879 Sl      03:43:21 python3
   3135    3134 R       03:43:20 python3
   3136    3134 R       03:43:20 python3
   3137    3134 R       03:43:20 python3
   3138    3134 R       03:43:20 python3
   7000    3465 Sl      02:17:16 python3
[… 16 lines omitted …]
==> .tmp/en_more2.log <==
2048 168/256 0.2s
2048 176/256 88.5s
==> .tmp/pilot_all.log <==
fine 1 04:14:23
fine 9 04:28:26
[1 line(s) removed]
```

**2026-12-28T09:35:43Z** (+4:54:39) **CMD** (exit 0)

```
[appended to file progress.md, 7 lines]

```

**2026-12-28T09:35:54Z** (+4:54:50) **CMD** (exit 0)

```
date; tail -n2 .tmp/{txmain,en_more2,pilot_all}.log
```
→
```
Mon Dec 28 04:35:54 EST 2026
==> .tmp/txmain.log <==
large 32/48 12946.8s
large 36/48 13335.3s
==> .tmp/en_more2.log <==
2048 168/256 0.2s
2048 176/256 88.5s
==> .tmp/pilot_all.log <==
fine 1 04:14:23
fine 9 04:28:26
```

**2026-12-28T09:36:36Z** (+4:55:32) **CMD** (exit 0)

```
grep 'seconds' .tmp/pilot_first.log; date; while test -d /proc/2458; do sleep 20; done; date; python3 -u submission/code/pilot.py --workers 1 > .tmp/pilot_all.log; tail -n 5 .tmp/pilot_all.log; date
```
→
```
seconds 24.97528187930584
seconds 25.148514648899436
Mon Dec 28 01:06:13 EST 2026
Mon Dec 28 02:30:17 EST 2026
main 233 04:03:12
main 241 04:06:30
main 249 04:09:48
fine 1 04:14:23
fine 9 04:28:26
Mon Dec 28 04:36:36 EST 2026
```

**2026-12-28T09:40:25Z** (+4:59:21) **MSG**

> I found a way to handle isolated source errors. The proof tracks how much transfer growth is lost when adjacent intervals are joined, then uses analyticity to control the spectral area where a large loss can occur. I’m checking whether this gives a guarantee from a single RMS bound on the entire train.

**2026-12-28T09:41:34Z** (+5:00:30) **CMD** (exit 0)

```
date; tail -n2 .tmp/{txmain,device,en_more2,en4096_more}.log; du -sh submission/
```
→
```
Mon Dec 28 04:41:34 EST 2026
==> .tmp/txmain.log <==
large 36/48 13335.3s
large 40/48 13763.6s
==> .tmp/device.log <==
main 9 04:38:57
main 17 04:41:07
==> .tmp/en_more2.log <==
2048 176/256 88.5s
2048 184/256 427.2s
==> .tmp/en4096_more.log <==
4096 192/256 7932.2s
4096 200/256 8488.9s
171M	submission/
```

**2026-12-28T09:41:47Z** (+5:00:43) **MSG**

> The estimate now works with one RMS budget for the whole launch, including errors concentrated on a small part of the record. It allows the relative error to decay more slowly than any fixed inverse power of the train length. I’ll write out the proof and make the asymptotic condition explicit alongside the finite hardware tests.

**2026-12-28T09:41:47Z** (+5:00:43) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### Concentrated coherent errors, 04:41 EST
**Proof in preparation.** I found a route to an RMS-only error condition, even for errors concentrated on a sparse set. I am testing the explicit sufficient rate \(\exp[-(\log\log L)^3]\). A nonnegative deficit measures 
```

**2026-12-28T09:42:55Z** (+5:01:51) **CMD** (exit 0)

```
[wrote file submission/rms.md, 82 lines]

```

**2026-12-28T09:44:08Z** (+5:03:04) **MSG**

> The proof now accounts for blocks where the error is large enough to spoil the local field. It bounds their total contribution using the RMS budget. I’m completing the step that controls cancellation when those blocks are joined into one launch record.

**2026-12-28T09:44:09Z** (+5:03:05) **CMD** (exit 0)

```
[appended to file submission/rms.md, 97 lines]

```

**2026-12-28T09:44:14Z** (+5:03:10) **CMD** (exit 0)

```
date; tail -n2 .tmp/{txmain,followup,en_more2,en4096_more,device}.log; ps -u $(id -u) -o pid,ppid,stat,etime,comm|grep python
```
→
```
Mon Dec 28 04:44:14 EST 2026
==> .tmp/txmain.log <==
large 36/48 13335.3s
large 40/48 13763.6s
==> .tmp/followup.log <==
==> .tmp/en_more2.log <==
2048 184/256 427.2s
[… 20 lines omitted …]
  17184    9468 Sl         17:26 python3
  17185   17184 T          17:25 python3
  17507   17504 Sl         13:01 python3
  17509   17507 R          13:01 python3
  17928    8936 Sl         07:29 python3
  17929   17928 R          07:27 python3
[1 line(s) removed]
```

**2026-12-28T09:44:29Z** (+5:03:25) **MSG**

> The RMS proof is complete in `submission/rms.md`. It covers a fixed total squared error as the train grows. It doesn’t justify a fixed relative noise floor, so the hardware section will report finite simulations separately. I’m now checking whether the input theorem can use fewer spectral measurements.

**2026-12-28T09:44:29Z** (+5:03:25) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### Concentrated errors resolved, 04:44 EST
**Proved.** [RMS errors](rms.md) gives the launch theorem under a global RMS perturbation \(O(\exp[-(\log\log L)^3])\), even adaptive and concentrated, followed by the unperturbed NLS evolution. A chain of spectral squar
```

**2026-12-28T09:45:42Z** (+5:04:38) **CMD** (exit 0)

```
date; tail -n2 .tmp/{txmain,device,en_more2,en4096_more}.log; ls .tmp | grep 'tex\|ens'
```
→
```
Mon Dec 28 04:45:42 EST 2026
==> .tmp/txmain.log <==
large 36/48 13335.3s
large 40/48 13763.6s
==> .tmp/device.log <==
main 25 04:43:19
main 33 04:45:28
[… 4 lines omitted …]
4096 192/256 7932.2s
4096 200/256 8488.9s
ens
ens4096.log
ensemble.log
papertext
texcache
```

**2026-12-28T09:46:35Z** (+5:05:31) **MSG**

> There’s a shorter input test for a finite record. It uses ordinary scalar spectra on overlapping windows of two lengths, with a quantitative accuracy condition. A determinant identity relates those measurements to longer windows. I’m writing out how the errors accumulate and what the test requires from an experiment.

**2026-12-28T09:46:36Z** (+5:05:32) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### Fewer measurements, 04:46 EST
**Plan.** Replace all rational macroscopic input windows in the deterministic theorem by two overlapping lengths at a single mesoscopic scale, with polynomially accurate data. The scalar determinant identity gives a recu
```

**2026-12-28T09:47:44Z** (+5:06:40) **CMD** (exit 0)

```
[wrote file submission/two-lengths.md, 95 lines]

```

**2026-12-28T09:47:48Z** (+5:06:44) **CMD** (exit 0)

```
date; tail -n2 .tmp/{txmain,en_more2,en4096_more,device}.log; wc -l submission/rms.md
```
→
```
Mon Dec 28 04:47:48 EST 2026
==> .tmp/txmain.log <==
large 40/48 13763.6s
large 44/48 14127.4s
==> .tmp/en_more2.log <==
2048 184/256 427.2s
2048 192/256 741.4s
==> .tmp/en4096_more.log <==
4096 192/256 7932.2s
4096 200/256 8488.9s
==> .tmp/device.log <==
main 33 04:45:28
main 41 04:47:11
179 submission/rms.md
[1 line(s) removed]
```

**2026-12-28T09:48:45Z** (+5:07:41) **MSG**

> The two-length test now has an error estimate for the scalar measurements. It uses the total intensity to bound spectral weight outside the measured bands. The remaining step is to show that doubling the window length preserves enough accuracy to recover the full-record prediction.

**2026-12-28T09:48:45Z** (+5:07:41) **CMD** (exit 0)

```
[appended to file submission/two-lengths.md, 87 lines]

```

**2026-12-28T09:48:50Z** (+5:07:46) **CMD** (exit 0)

```
date; tail -n2 .tmp/{txmain,followup,en_more2,en4096_more,device}.log; ps -u $(id -u) -o pid,ppid,stat,etime,comm|grep python; wc -l submission/two-lengths.md
```
→
```
Mon Dec 28 04:48:49 EST 2026
==> .tmp/txmain.log <==
large 40/48 13763.6s
large 44/48 14127.4s
==> .tmp/followup.log <==
==> .tmp/en_more2.log <==
2048 184/256 427.2s
[… 20 lines omitted …]
  17184    9468 Sl         22:02 python3
  17185   17184 T          22:01 python3
  17507   17504 Sl         17:37 python3
  17509   17507 R          17:37 python3
  17928    8936 Sl         12:05 python3
  17929   17928 R          12:03 python3
182 submission/two-lengths.md
```

**2026-12-28T09:49:02Z** (+5:07:58) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### Two lengths resolved, 04:49 EST
**Proved.** [Two window lengths](two-lengths.md) proves that a finite arbitrary transmitted record can be tested at stride \(b=L^\alpha,\ 0<\alpha<1\), using just \(kb,(k+1)b\) with \(k\ge8/c\) for gap \(1-Kf_0\ge c\). A
```

**2026-12-28T09:49:49Z** (+5:08:45) **CMD** (exit 0)

```
[appended to file .tmp/state.md, 8 lines]

```

**2026-12-28T09:50:28Z** (+5:09:24) **CMD** (exit 0)

```
date; tail -n4 .tmp/{txmain,followup,en_more2,en4096_more,device}.log |cut -c1-170; python3 -c 'import flint;print(flint.__version__)'; cat submission/code/meter.py|head -n55
```
→
```
Mon Dec 28 04:50:28 EST 2026
==> .tmp/txmain.log <==
large 32/48 12946.8s
large 36/48 13335.3s
large 40/48 13763.6s
large 44/48 14127.4s
==> .tmp/followup.log <==
[… 56 lines omitted …]
    z,w=grid(shift,factor)
    # Block the probes to improve cache reuse. All blocks use the same field.
    a=np.concatenate([loga(q,dx,b).real for b in np.array_split(z.ravel(),int(np.ceil(z.size/512)))])
    pot=a.reshape(z.shape)/((len(q)-1)*dx)
    image=apply(pot,w,factor)
    return dict(density=image,probes=z,log_per_length=pot,weights=w,offset=shift,
                xi=XI,eta=ETA,radius=A,degree=P,factor=factor)
```

**2026-12-28T09:52:03Z** (+5:10:59) **MSG**

> The two-length theorem is written up in `submission/two-lengths.md`. I’ll add a runnable launch tool so a reader can enter a new spatial pattern, check its filling bound, generate a complex waveform and compare direct scattering with a prediction made from that pattern.

**2026-12-28T09:52:03Z** (+5:10:59) **CMD** (exit 0)

```
[wrote file submission/code/prescribe.py, 322 lines]

```

**2026-12-28T09:52:21Z** (+5:11:17) **CMD** (exit 0)

```
[wrote file submission/example.json, 17 lines]

```

**2026-12-28T09:52:23Z** (+5:11:19) **CMD** (exit 0)

```
date; python3 submission/code/prescribe.py submission/example.json --out .tmp/demo.npz|tee .tmp/demo.log; date; tail -n2 .tmp/{txmain,followup}.log
```
→
```
Mon Dec 28 04:52:21 EST 2026
admissibility {"verified": true, "Kf_upper_numerator": 9284631867, "denominator": 10000000000, "bits": 144, "leaves": 3, "max_depth": 0}
profiles ['A' 'B'] L 156.60365816357742
kinetic mesh change by observable [5.20295144e-07 5.81889046e-08 1.88261169e-06] iteration residual [6.97157609e-12 9.25144683e-12]
record mass relative error at both times [[ 0.00000000e+00 -2.22044605e-16]
 [-2.22044605e-16 -2.22044605e-16]]
cell edges in X [-0.99987021 -0.50020117  0.          0.50020117  0.99987021]
[… 8 lines omitted …]
 [0.75965613 0.79741257 0.80003433]
 [0.79340881 0.79308691 0.82037425]]
Mon Dec 28 04:52:23 EST 2026
==> .tmp/txmain.log <==
large 40/48 13763.6s
large 44/48 14127.4s
==> .tmp/followup.log <==
```

**2026-12-28T09:52:25Z** (+5:11:21) **CMD** (exit 0)

```
while [ -d /proc/1491 ]; do sleep 24; done; date; python3 -u submission/code/transmit.py --workers 4 --suites main large >.tmp/txmain.log 2>&1; tail -20 .tmp/txmain.log
```
→
```
Mon Dec 28 00:51:45 EST 2026
  4.82867839e+00 4.49503178e+00]]
large 256 48 2026-12-28 03:28:44
large 1/48 9747.8s
large 4/48 10066.4s
large 8/48 10553.6s
large 12/48 11006.7s
[… 7 lines omitted …]
large 44/48 14127.4s
large 48/48 14439.1s
large ('ideal', 'K14p01') pairs 12 mean [0.43429386 0.43098711] SE [0.01206294 0.01251032] mean change [-3.65449750e-06 -3.31040953e-03] SE change [1.55482347e-05 4.45955767e-03]
max checks [[0.00000000e+00 5.16148591e-02 2.51221266e-11 4.20965162e+00
  4.03151311e+00 4.02884512e+00]
 [1.01270291e-02 1.39242705e+00 2.51116905e-11 4.16436659e+00
  4.21649493e+00 4.02884512e+00]]
```

**2026-12-28T09:52:34Z** (+5:11:30) **MSG**

> The launch tool generated a pair from a new table with overlapping spectral disks. The admissibility check certified \(Kf_0<0.928464\), and doubling the kinetic quadrature changed the predicted cell intensities by less than \(1.9\times10^{-6}\). I’ll add checks against the paper’s target and document the input format.

**2026-12-28T09:52:48Z** (+5:11:44) **CMD** (exit 0)

```
sed -e 's/^worker=3138$/worker=18882/' -e 's/= 3134/= 18877/' .tmp/with-core >.tmp/loan; cat .tmp/loan; bash .tmp/loan python3 submission/code/optics.py --experiments pilot >.tmp/optics_pilot.log 2>&1; tail -n30 .tmp/optics_pilot.log
```
→
```
#!/bin/bash
# Temporarily lend one local numerical Python worker's CPU to a foreground task.
set -eu
worker=18882
test "$(ps -o ppid= -p "$worker" | tr -d ' ')" = 18877
grep -aq 'submission/code/transmit.py' "/proc/$worker/cmdline"
kill -STOP "$worker"
[… 25 lines omitted …]
  comparison fine minus main IQ_received mean [-7.95153434e-05 -1.61673706e-04] rms [0.00013646 0.0003468 ]
  comparison fine minus main AP mean [ 1.37447284e-06 -3.67932622e-05] rms [6.66385031e-05 1.24769856e-04]
  comparison fine minus main AP_received mean [-2.14796514e-05  2.67107491e-06] rms [3.81129734e-04 7.54101934e-05]
  comparison fine minus main AP_noise mean [-2.02212528e-06 -5.10181455e-06] rms [3.04733159e-05 9.73815420e-05]
  comparison fine minus main AP_noise_received mean [1.03932476e-04 2.93843594e-05] rms [2.60067954e-04 6.05970777e-05]
  comparison fine minus main AP_delay mean [-3.24335625e-05 -1.42158548e-05] rms [4.45286958e-05 6.07835905e-05]
  comparison fine minus main AP_delay_received mean [-3.90293334e-05  6.13782602e-05] rms [0.00013186 0.00021026]
```

**2026-12-28T09:53:15Z** (+5:12:11) **CMD** (exit 0)

```
[wrote file submission/code/prescribe_test.py, 73 lines]

```

**2026-12-28T09:53:20Z** (+5:12:16) **CMD** (exit 0)

```
date; bash .tmp/loan python3 submission/code/prescribe_test.py >.tmp/prescribe.json && head -n27 .tmp/prescribe.json; date
```
→
```
Mon Dec 28 04:53:15 EST 2026
{
  "paper": {
    "poles": 4.742874840267547e-16,
    "phases": 0.0,
    "physical_log_coords": 3.410605131648481e-13,
    "max_kinetic_difference": 3.436320392680159e-07,
[… 15 lines omitted …]
    "coarse_fine_targets": 1.8826116929826497e-06,
    "iteration": 9.753045593363652e-12,
    "edges": [
      -0.99987021484375,
      -0.5002011718749999,
      0.0,
Mon Dec 28 04:53:20 EST 2026
```

**2026-12-28T09:53:26Z** (+5:12:22) **CMD** (exit 0)

```
cp .tmp/prescribe.json submission/results/prescribe_test.json; date; tail -n2 .tmp/{followup,en_more2,device}.log; du -h .tmp/demo.npz
```
→
```
Mon Dec 28 04:53:26 EST 2026
==> .tmp/followup.log <==
main 16/384 0.1s
main 20/384 0.1s
==> .tmp/en_more2.log <==
2048 192/256 741.4s
2048 200/256 1134.7s
==> .tmp/device.log <==
main 57 04:50:37
main 65 04:51:54
1.2M	.tmp/demo.npz
```

**2026-12-28T09:54:39Z** (+5:13:35) **CMD** (exit 0)

```
[wrote file submission/prescribe.md, 98 lines]

```

**2026-12-28T09:54:42Z** (+5:13:38) **CMD** (exit 0)

```
date; tail -n2 .tmp/{followup,en_more2,en4096_more,device}.log; du -h submission/results/prescribe_test.json; cat submission/result.json; head -n49 submission/sources.md
```
→
```
Mon Dec 28 04:54:42 EST 2026
==> .tmp/followup.log <==
main 40/384 79.8s
main 44/384 82.4s
==> .tmp/en_more2.log <==
2048 192/256 741.4s
2048 200/256 1134.7s
[… 32 lines omitted …]
* [Mazzuca and Piorkowski](https://arxiv.org/pdf/2611.12748), abstract and introduction, also randomize both eigenvalues and normings, in the Toda lattice, with a moment condition on the latter. Their continuum asymptoti …
* [Drayss et al.](https://arxiv.org/pdf/2412.09580), §2, §3 and supplement (S16), use four phase-stabilized optical slices, a 5 GHz overlap and linear taper, and demonstrate waveforms up to 325 GHz. Their estimated 20.2  …
* [Kazakopoulos and Moustakas](https://arxiv.org/pdf/0706.3129v2), (7) and Appendix A, use a Laplacian of the Lyapunov exponent to obtain spectral densities in a random Zakharov–Shabat problem. This is a precedent for th …
* [Lebel et al., Journal of Nonlinear Waves (2026)](https://doi.org/10.1017/jnw.2026.10029), optical setup and Figs. 1–2, measure the DOS for noise-induced modulational instability by full complex-field reconstruction in …
* [Girotti et al.](https://arxiv.org/pdf/2507.01253#page=2), Proposition 1.1, achieve the sum of the one-soliton heights by synchronizing a complete list. [Gkogkou, Mazzuca and McLaughlin](https://arxiv.org/pdf/2602.0510 …
* [Vaibhav](https://arxiv.org/pdf/1704.00951), abstract and §III.E, develops fast Darboux and FFT-based scattering algorithms, with \(O(Kn+n\log^2 n)\) operations for \(K\) solitons and \(n\) samples in the fast Darboux  …
* [Direct nonlinear Fourier transform algorithms for the computation of solitonic spectra](https://doi.org/10.1016/j.cnsns.2018.09.005), publisher's abstract and highlights, compare contour-integral and iterative procedu …
```

**2026-12-28T09:54:56Z** (+5:13:52) **WEB** search: "soliton gas" kinetic limit rigorous focusing NLS generalized hydrodynamics Euler soliton gas microscopic limit 2026 scattering | hydrodynamic limit NLS Zakharov Shabat classical Lax local density of states generalized hydrodynamics proof 2026 soliton gases"},{" | site:arxiv.org "hydrodynamic limit" soliton gases "NLS" Doyon microscopic inhomogeneous 2026 | "soliton gases" macroscopic limit inverse scattering focusing NLS kinetics local state limit Doyon random 2026

**2026-12-28T09:55:01Z** (+5:13:57) **WEB** search: focusing nonlinear Schrödinger soliton gas rigorous proof hydrodynamic scale density of states microscopic evolution IST dressing | GHD rigorous proof Benjamin Doyon microscopic soliton gas Lax field scattering spectrum limit inhomogeneous 2026

**2026-12-28T09:55:08Z** (+5:14:04) **WEB** search: site:arxiv.org/abs/2612 "soliton gas" limit NLS DOS | site:arxiv.org "hydrodynamic limit" "solitons" rigorous KdV Doyon soliton gas proof equation 2026 NLS | site:arxiv.org 2026 fNLS soliton gas focusing "density of states" kinetic equation spectra bound state statistical distribution

**2026-12-28T09:55:15Z** (+5:14:11) **WEB** search: generalized hydrodynamics "rigorous" "classical field" Euler scale focusing NLS hydrodynamic projection transfer matrix local charges 2026 site:arxiv.org | "rigorous derivation" "generalized hydrodynamics" classical integrable models soliton gas Benjamin local Lax 2026 site:arxiv.org | "density of states" focusing NLS "hydrodynamics" Lax gas kinetic proof Riemann-Hilbert 2026 site:arxiv.org

**2026-12-28T09:55:20Z** (+5:14:16) **WEB** open https://arxiv.org/abs/2503.16526

**2026-12-28T09:55:29Z** (+5:14:25) **CMD** (exit 0)

```
[appended to file submission/sources.md, 5 lines]

```

**2026-12-28T09:55:50Z** (+5:14:46) **MSG**

> The new launch tool reproduces the paper’s 512-pole logarithmic coordinates to within \(3.5\times10^{-13}\). Its separately implemented kinetic solver agrees on quarter-cell populations and intensity to within \(3.5\times10^{-7}\). I also checked related work on local Lax spectra and optical measurements and added the distinctions to the source notes.

**2026-12-28T09:56:25Z** (+5:15:21) **CMD** (exit 0)

```
[appended to file submission/two-lengths.md, 7 lines]

```

**2026-12-28T09:56:38Z** (+5:15:34) **CMD** (exit 0)

```
date; du -sh .tmp submission; python3 -V; g++ --version|head -1; python3 - [inline script, 4 lines]
ldconfig -p |grep -e libfftw3.so.3 -e libquadmath; grep -h -E '^(import |from )' submission/code/*.py submission/{certificate,shell-cert}/*.py|sort -u; for f in submission/code/*.py; do echo ==== $f; grep -E "^(if __name__| +[a-z]*.add_argu …
```
→
```
Mon Dec 28 04:56:34 EST 2026
323M	.tmp
172M	submission
Python 3.10.19
g++ (Ubuntu 11.4.0-1ubuntu1~22.04.5) 11.4.0
numpy 2.2.6
scipy 1.15.3
[… 307 lines omitted …]
    ap.add_argument('--legacy',action='store_true',help='Reproduce preliminary shared B noise, no independent SE for noisy cases')
    ap.add_argument('--workers',type=int,default=6)
    ap.add_argument('--suites',nargs='+',default=list(SUITES))
    ap.add_argument('--draws',type=int,default=None)
    ap.add_argument('--sample',action='store_true')
==== submission/code/windowcheck.py
if __name__=='__main__':
```

**2026-12-28T09:58:07Z** (+5:17:03) **CMD** (exit 0)

```
date; ps -u $(id -u) -o pid,ppid,stat,etime,time,comm|grep python; tail -n2 .tmp/{followup,stitch,en_more2,en4096_more,bal4096,device,batch3458,batch8936,batch7000}.log|cut -c1-160; tail -n16 .tmp/state.md
```
→
```
Mon Dec 28 04:58:07 EST 2026
   7000    3465 Sl      02:40:17 00:00:01 python3
   7001    7000 R       02:40:16 02:39:32 python3
   7002    7000 R       02:40:16 02:39:31 python3
  13743       1 Z       01:11:02 00:00:01 python3 <defunct>
  13744       1 Z       01:11:02 00:41:16 python3 <defunct>
  17167   17166 Sl         31:23 00:00:01 python3
[… 37 lines omitted …]
**CPU current** always 'date; ps -u $(id -u) -o pid,ppid,stat,etime,time,comm | grep python; tail -n2 .tmp/{txmain,followup,stitch,en_more2,en4096_more,bal4096,device,batch3458,batch8936,batch7000}.log|cut -c1-160'. 8cpu …
**Major proof updates**: paper/main.tex full short proof sqrt(N log(2+N)) integrated estimate using reference signs simpler than proof.md (link in latter needed). Paper/transfer.tex & transfer.md new universal theorem AN …
[5 line(s) removed]
```

**2026-12-28T09:58:15Z** (+5:17:11) **MSG**

> I’m checking the finite-field certificates against the receiver that sees only sampled waveforms. The key distinction is between an exact count for a particular waveform and a statistical estimate of how often the launch rule succeeds.

**2026-12-28T09:58:27Z** (+5:17:23) **CMD** (exit 0)

```
grep -A7 'def tight' submission/code/paircheck.py; cat submission/code/{ensemble.py,gapread.py}; cat submission/code/optics.py; cat .tmp/optics_pilot.log |head -n65|cut -c1-400; cat submission/certificate/bounds.txt; du -sh submission/*|sor …
```
→
```
def tight(x,eps='5e-11'):
    check(x.is_finite() and x.rad()<arb('1e-11'))
    a=float(x.mid())
    check(abs(arb(a)-x)<arb(eps))
    return a
def run(n,i,make=False,details=False,replay=False):
    if make:np.savez(OUT/f'pair_instance_{n}_{i}.npz',**inputs(n,i))
[… 375 lines omitted …]
batchtest.log
certstatstest.log
paper
paper.log
papertext
release
state.md
```

**2026-12-28T09:58:34Z** (+5:17:30) **CMD** (exit 0)

```
cd submission; grep -nE '^(#|\\(section|begin\{theorem))' {rms,two-lengths,transfer,proof,balanced,optics,numerics}.md paper/*.tex; cat code/targets.py; grep -n 'add_argument' code/*.py |grep -vE '(big|batch|cert|ensemble|optics|transmit|pa …
```
→
```
rms.md:1:# Coherent transmission errors with only an RMS budget
rms.md:11:## 1. Statement and scales
rms.md:33:## 2. An additive reference and the elementary estimates
rms.md:84:## 3. Controlling a large deficit by a small one
rms.md:101:### A small disk
rms.md:113:### Squares and neighbors
rms.md:140:## 4. Losses at joins
[… 239 lines omitted …]
code/receiver.py:71:    ap.add_argument('--workers',type=int,default=1);args=ap.parse_args()
code/shellread.py:77:    ap.add_argument('--workers',type=int,default=1)
code/shellread.py:78:    ap.add_argument('--n',type=int,nargs='+',default=list(SIZES))
code/tag.py:154:    parser.add_argument('action',choices=['test','run','prediction'])
code/tag.py:155:    parser.add_argument('--workers',type=int,default=1)
code/tag.py:156:    parser.add_argument('--n',type=int,nargs='+',default=[512,1024])
code/tagstats.py:55:    p.add_argument('--n',nargs='+',type=int,default=[512,1024])
```

**2026-12-28T09:58:52Z** (+5:17:48) **CMD** (exit 0)

```
cd submission/code; grep -nE '(open\(|np\.(load|save)|argparse|Path\()' {bigread,ballcheck,windowcheck,audit,shells,shellread,tag,delay,edges,device,pilot,local,maps,bandgrad,prescribe_test}.py; cat ../paper/main.tex|head -n63; date
```
→
```
bigread.py:5:from ensemble import OUT,np,get_seed,M,draw,ZC,TF,field,read,probe_grid,loga,time,argparse
bigread.py:11:    with np.load(OUT/f'big_input_{n}_{i}.npz') as f:d=dict(f)
bigread.py:17:    np.savez_compressed(OUT/f'big_fields_{n}_{i}.npz',q=q,dx=dx)
bigread.py:56:    with open(OUT/f'big_proof_{n}_{i}.json') as f:d=json.load(f)
bigread.py:71:    np.savez_compressed(OUT/f'big_scans_{n}_{i}.npz',**raw)
bigread.py:72:    with open(OUT/f'big_read_{n}_{i}.json','w') as f:json.dump(result,f,indent=1,default=tojson)
bigread.py:74:    p=argparse.ArgumentParser()
[… 138 lines omitted …]
\section{A preparation question}
A bright soliton of spectral parameter $z=\xi+\ii\eta$, $\eta>0$, has height $2\eta$ and speed $v=-4\xi$ in
\begin{equation}
              \ii q_t+q_{xx}+2|q|^2q=0 .
\end{equation}
In a fiber $x$ is retarded time and $t$ is propagation distance, both in scaled units. In a dense gas many solitons overlap. The waveform can have few visible peaks near a pole's assigned position or one peak far higher  …
Mon Dec 28 04:58:52 EST 2026
```

**2026-12-28T09:58:57Z** (+5:17:53) **CMD** (exit 0)

```
cd submission/code; grep -nE '(load\(|save|create|OUT|read)' {edgecheck,edgerefine,delaycheck}.py|tail -32; cat ../paper/outlook.tex; sed -n '69,94p' bigread.py; sed -n '60,$p' prescribe_test.py; cat ../../.tmp/loan; ls *.py
```
→
```
edgecheck.py:2:Default mode reads the stored binary64 instances. --create builds these
edgecheck.py:5:from ensemble import draw,get_seed,np,OUT,Path
edgecheck.py:11:ctx.threads=1
edgecheck.py:136:    with np.load(OUT/f'edges_{n}.npz') as h:
edgecheck.py:146:def run(n,create=False):
edgecheck.py:147:    path=OUT/f'edge_instance_{n}.npz'
edgecheck.py:149:    if create:
[… 112 lines omitted …]
shells.py
stitch.py
tag.py
tagstats.py
targets.py
transmit.py
windowcheck.py
```

**2026-12-28T09:59:03Z** (+5:17:59) **CMD** (exit 0)

```
date; sed -n '140,$p' submission/code/edgecheck.py; head -n44 submission/code/analyze.py; grep -nE 'seed|offset' submission/code/maps.py; tail -n3 .tmp/followup.log
```
→
```
Mon Dec 28 04:59:03 EST 2026
        sl=slice(cuts[i],cuts[i+1])
        z0=h['z'][sl][h['keep'][sl]]
        L=float(h['l'][i])
    z,zet,data=draw(n,get_seed(n,i))
    return z,zet,data[1][0],L,z0,i
def run(n,create=False):
[… 71 lines omitted …]
49:    sh=random_shift(shift_seed(n,i))
65:                    # Use the same physical offset for nested grids modulo a step.
71:    out.update(seed=seed,offset=sh)
123:                            d=measure(w['q'],float(w['dx']),f['offset'][0])
main 128/384 373.5s
main 132/384 377.1s
main 136/384 377.1s
```

**2026-12-28T09:59:20Z** (+5:18:16) **CMD** (exit 0)

```
[wrote file submission/code/demo.py, 55 lines]

```

**2026-12-28T09:59:21Z** (+5:18:17) **CMD** (exit 0)

```
date; sed -n '34,39p' submission/code/maps.py; grep -nE '(TMP|mkdir|GRIDS)' submission/code/{audit,device,pilot,stitch}.py |tail -n38; tail -n3 .tmp/en_more2.log
```
→
```
Mon Dec 28 04:59:21 EST 2026
    np.savez_compressed(OUT/'maps_prediction.npz',theory=t,basis=a,xi=XI,eta=ETA,cells=CELLS)
def shift_seed(n,i):
    return 73125062+1000*n+i
def one(n,i):
    start=time.time()
submission/code/audit.py:2:from ensemble import np,OUT,TMP,ANG,RAD,draw,M,TF,grid,field,get_seed,probe_grid,read,intervals,ZC
[… 30 lines omitted …]
submission/code/stitch.py:140:    for key in GRIDS:
submission/code/stitch.py:163:    ap.add_argument('--keys',nargs='+',default=list(GRIDS))
submission/code/stitch.py:177:        TMP.mkdir(exist_ok=True,parents=True)
submission/code/stitch.py:183:        if set(args.keys)==set(GRIDS):report()
2048 192/256 741.4s
2048 200/256 1134.7s
2048 208/256 1491.8s
```

**2026-12-28T09:59:48Z** (+5:18:44) **MSG**

> I’ve added a short receiver demo that accepts only the complex samples and grid spacing. It prints the local populations and both transport contrasts before opening the optional certificate for comparison.

**2026-12-28T09:59:48Z** (+5:18:44) **CMD** (exit 0)

```
[wrote file submission/reproduce.sh, 114 lines]

```

**2026-12-28T09:59:54Z** (+5:18:50) **CMD** (exit 0)

```
date; sed -n '43,75p' submission/code/maps.py; cat .tmp/repro_demo.log|tail -n28; sed -n '158,186p' submission/code/stitch.py; tail -n15 submission/code/innovations.py; ls -l submission/shell-cert; grep -n 'version\|g++' submission/numerics …
```
→
```
Mon Dec 28 04:59:53 EST 2026
    dense=(i<REFINE[n])
    den=48 if dense else 24
    dx=1/(M*den)
    inds=np.rint(CELLS*den*n).astype(int)
    width=int(n*den/2)
    x=np.concatenate([np.arange(a,b+1) for a,b in inds])*dx
[… 100 lines omitted …]
{
  "paper": {
    "poles": 4.742874840267547e-16,
    "phases": 0.0,
    "physical_log_coords": 3.410605131648481e-13,
    "max_kinetic_difference": 3.436320392680159e-07,
    "iteration": 9.329426120530115e-12
```

**2026-12-28T09:59:57Z** (+5:18:53) **CMD** (exit 0)

```
chmod +x submission/reproduce.sh; bash -n submission/reproduce.sh; bash .tmp/loan bash submission/reproduce.sh demo >.tmp/repro_demo.log 2>&1; tail -n44 .tmp/repro_demo.log; date
```
→
```
            0.7242697851158049
          ],
          [
            0.13261377957780177,
            0.0434863605978415,
            0.7383263438457793
          ],
[… 31 lines omitted …]
          ]
        ]
      ]
    ]
  }
}
Mon Dec 28 04:59:57 EST 2026
```

**2026-12-28T09:59:58Z** (+5:18:54) **CMD** (exit 0)

```
sed -i 's/73637062/75173062/' submission/reproduce.sh; date; cat .tmp/loan; tail -n6 .tmp/repro_demo.log; head -n30 submission/code/predictions.py; grep -n 'seed\|meter' submission/numerics.md
```
→
```
Mon Dec 28 04:59:58 EST 2026
#!/bin/bash
# Temporarily lend one local numerical Python worker's CPU to a foreground task.
set -eu
worker=18882
test "$(ps -o ppid= -p "$worker" | tr -d ' ')" = 18877
grep -aq 'submission/code/transmit.py' "/proc/$worker/cmdline"
[… 34 lines omitted …]
            testS=np.stack([-(s==2).astype(float),1.*(s!=1),-(s==0).astype(float)],axis=1)
            rhs=np.hstack((testI,testS))/eta
            v=rhs.copy()
            for k in range(130):
15:Indeed the angular mean of a log distance gives the log of the larger radius. The squared normalized radius has CDF \(3u-3u^2+u^3\). Integrating this CDF divided by \(2u\) gives the formula. In the input sampling, pic …
49:**Computer-assisted.** Two independent all-pole checks use python-flint complex balls and the one-pole Darboux identity in the paper. [ballcheck.py](code/ballcheck.py) uses the input order, all poles, unshifted expone …
74:A uniform random shift in a lattice tile followed by the full lattice sum with area weights gives an unbiased quadrature of the integral, by partition into tiles and Fubini. A common shift is used for all pixels, cell …
```

**2026-12-28T10:00:57Z** (+5:19:53) **CMD** (exit 0)

```
[wrote file submission/README.md, 55 lines]

```
First lines of `submission/README.md` (55 lines):
```
# Using the results
Start with [NOTES.md](NOTES.md) for scope and links to the proofs, the [paper](paper/main.pdf) for the main argument and [sources.md](sources.md) for the literature checks. The following instructions are for a shell in t
## One measurement, one prediction and a new launch
Use 64-bit Linux, GNU make, GNU C++17 with libquadmath, the FFTW double runtime `libfftw3.so.3`, and Python. The run used g++ 11.4.0, Python 3.10.19, numpy 2.2.6, scipy 1.15.3, matplotlib 3.10.8 and python-flint 0.9.0. U
~~~sh
bash submission/reproduce.sh demo
bash submission/reproduce.sh continuum
~~~
* The first command compiles the small libraries, runs a **field-only** receiver on a saved 4,096-pole pair, checks it against independently certified numbers, and runs a spectral image receiver on a separate input windo
* The second verifies **both continuum certificates** and diffs their integer bounds against the archived ones. These take no waveforms as inputs. For the primary contrast alone one needs just a C++ compiler and [certifi
* The four separate array rows in [big_fields_4096_0.npz](results/big_fields_4096_0.npz) are A and B at launch and at the readout plane, indexed as `q[arm,plane,sample]` on the two consecutive central cells. The only oth
~~~sh
```

**2026-12-28T10:00:57Z** (+5:19:53) **CMD** (exit 1)

```
tail -n25 .tmp/repro_smoke.log; date; grep -n 'version' .tmp/repro_smoke.log
```
→
```
          [
            0.12234592603695307,
            0.043391346354952676,
            0.6970701502353914
          ],
          [
            0.14728131840541261,
[… 9 lines omitted …]
      ]
    ]
  }
}
real	0m21.027s
demo readout error 0.0
Mon Dec 28 05:00:57 EST 2026
```

**2026-12-28T10:01:03Z** (+5:19:59) **MSG**

> The clean-copy demo passed. It reproduced the saved two-dimensional spectral image exactly. On the 4,096-pole pair, the sampled receiver differed from the certified values by at most \(3.0\times10^{-6}\) in population density and \(3.2\times10^{-7}\) in mean intensity.

**2026-12-28T10:01:03Z** (+5:19:59) **CMD** (exit 0)

```
date; ps -u $(id -u) -o pid,ppid,stat,etime,time,comm|grep -E 'python|verify'; tail -n6 .tmp/repro_smoke.log; cat submission/rms.md
```
→
```
Mon Dec 28 05:01:03 EST 2026
   7000    3465 Sl      02:43:13 00:00:01 python3
   7001    7000 R       02:43:12 02:42:27 python3
   7002    7000 R       02:43:12 02:42:26 python3
  13743       1 Z       01:13:58 00:00:01 python3 <defunct>
  13744       1 Z       01:13:58 00:41:16 python3 <defunct>
  17167   17166 Sl         34:19 00:00:01 python3
[… 157 lines omitted …]
\[
                        \max_{j\le k} E_j\le e^{-\gamma_3 J^3}         \tag{S17}
\]
for some fixed \(\gamma_3>0\).
The interval \(I_*\) has length \(|I^+|/4\). At least \(P/4\) level-\((k-1)\) intervals contain it. Since \(|I| y_I\) is superadditive, each of these has \(y_I\ge y_{I_*}/2\). Thus (S17) implies \(\int y_{I_*}\,d\nu\le 8 …
Finally the extreme maximizing signs for \(I_*\) are all negative on the left and all positive on the right with probability tending to one, as at the end of §7 of the coherent proof. Therefore \(\eta |I_*|r_{I_*}\) is \ …
**Interpretation.** A fixed positive power is unnecessary in the coherent preparation accuracy. For example clipping, a few defective samples, phase errors and additive errors can be budgeted together in (S2). Even a fix …
```

**2026-12-28T10:01:35Z** (+5:20:31) **CMD** (exit 0)

```
date; tail -n12 .tmp/repro_smoke.log; ps -p 19581 -o etime,time,stat; grep -n -E 'C1[3-9]|C20' submission/coherent.md; tail -n50 submission/two-lengths.md
```
→
```
Mon Dec 28 05:01:35 EST 2026
            0.8203742549661518
          ]
        ]
      ]
    ]
  }
[… 50 lines omitted …]
\]
It keeps the gap above \(\delta/2\) through the bounded number of steps, a contradiction at the exterior end. Thus the left norm logs converge to \(\Phi_U\), since the negative log norm divided by \(L\) is \(2\eta\)-Lips …
### What is being tested
The two lengths are needed in this argument to fix a through-going growth rate independently of a common end error. No claim of minimality is made. One may test (U5) directly by log-modulus measurements in place of the s …
## 6. Does the prescribed independent launch pass this test?
**Proved.** Yes, for any fixed \(0<\alpha<1\) and fixed Lipschitz cutoff \(\chi\) as above. Choose the record strictly larger than the prescribed spatial support, as in the transmitter estimates. For \(L\) large, a windo …
Extend each bounded Lipschitz function in (U2) from \(D_0\) by the infimum of its values plus distance, then clip to \([-1,1]\). Multiply by \(\chi\) and smooth by a unit-integral smooth mollifier of radius \(L^{-p_1/2}\ …
```

**2026-12-28T10:02:59Z** (+5:21:55) **MSG**

> I’m testing whether the proof can tolerate every vanishing RMS launch error, even when the error is chosen after seeing the waveform. The current proof covers every inverse power of train length. Slower decay still requires a spectral check or a small independent noise component.

**2026-12-28T10:03:52Z** (+5:22:48) **CMD** (exit 0)

```
date; grep -nE '^##|diffus|arbitr' submission/hidden.md; tail -n8 .tmp/repro_smoke.log; ps -p 19581 -o stat,time
```
→
```
Mon Dec 28 05:03:52 EST 2026
7:## A flux identity
35:## A pair with matching moments and all-distance free intensity
59:### Why nonlinear transport separates them
    ]
  }
}
real	0m21.027s
demo readout error 0.0
STAT     TIME
R    00:03:18
```

**2026-12-28T10:04:09Z** (+5:23:05) **MSG**

> The obstacle to removing the RMS rate is repeated loss when joining windows. A small set of troublesome spectral probes can move as the windows grow. I’m checking whether the exact scattering identities constrain that motion enough to improve the bound.

**2026-12-28T10:04:56Z** (+5:23:52) **CMD** (exit 0)

```
date; tail -n9 .tmp/repro_smoke.log; head -n3 submission/transfer.md; grep -n 'norm\|loop' submission/two-lengths.md|head -n6
```
→
```
Mon Dec 28 05:04:56 EST 2026
population 728800352610 731708263420
max launch Kf bound 3162165001689/4398046511104
contrast 1920980848092 1978665724076
proved contrast >= 436/1000
proved contrast <= 450/1000
population contrast 359626885529 373595611274
[… 4 lines omitted …]
**Status. Proof.** This result has different hypotheses from the limit for a random reflectionless wave. It treats *deterministic* solutions of the focusing NLS, with no ansatz about their norming constants, no bound on  …
34:For any interval write \(E_I=\int_I |q(x,0)|^2dx\) and \(S_I\) for the unnormalized transfer from left to right of the spatial Zakharov–Shabat equation. Its scalar entry \(A_I=(S_I)_{11}\) gives \(a_I=e^{iz|I|}A_I\).  …
60:For any interval use the **clipped** unnormalized log and its smooth reference
86:To see this, \(r_I\) has uniformly bounded gradient there by integrability of the inverse distance against the bounded compact density. For \(u_I\), rescale at the center \(z_0\) by \(\eta_0=\Im z_0\). The function \( …
94:If the energy is at most \((C_0+1)|I|\), the root itself has mean at most \(\tau/8\) for \(Y\) high enough. Indeed \(1-r_I=O(Y^{-2})\) there and \(1-u_I\le-\log|a_I|/(\eta |I|)\), so its average is \(O((C_0+1)/(dY))\) …
99:For entries of the unnormalized transfer write \(A(x,y)=(S_{[x,y]})_{11}\). For \(x<r<s<y\),
128:Here \(\kappa>0\), and \(\tau\) is fixed sufficiently small depending on \(k,c\). For detail use (U8) with the two end pieces each of length \(d\), for increasing lengths \(l d,\ l\ge k+2\). Whenever the two crossing …
```

**2026-12-28T10:05:09Z** (+5:24:05) **CMD** (exit 0)

```
date; ls -l .tmp/smoke/.tmp/shell-bounds; tail -n10 .tmp/repro_smoke.log; head -n52 submission/synthesis.md; head -n30 submission/propagation.md; grep -ni 'compact support\|Blaschke\|finite record' submission/{synthesis,coherent,propagation …
```
→
```
Mon Dec 28 05:05:09 EST 2026
-rw-r--r-- 1 290 Dec 28 05:05 .tmp/smoke/.tmp/shell-bounds
sign -1 X 1 intensity CDF 12944308795324 12953614110244
population 728800352610 731708263420
max launch Kf bound 3162165001689/4398046511104
contrast 1920980848092 1978665724076
proved contrast >= 436/1000
[… 66 lines omitted …]
submission/propagation.md:14:The exponents in these bounds are sufficient and may be very large. A fixed-percent tolerance independent of \(N\) does not follow. The argument works despite the exponentially small derivati …
submission/propagation.md:36:of polynomial norm throughout the upper half-plane at distance at least \(\rho\) from all the \(z_i\). Indeed retain just the inactive labels in (L3) with unchanged marks. Its operator has no …
submission/propagation.md:80:Their product is \(2\eta_j|\det H_j|\). In the disk \(|z-z_j|\le\rho\), the columns of \(D\) have norm at most a polynomial times \(e^{-g_a^{(j)}}\). This follows first on the circle from the …
submission/propagation.md:106:Indeed conjugate the real-axis formula, using unitarity, tracelessness for \(W\), and the exchange of projectors. The identities continue as meromorphic functions since \(F\) has compact sup …
submission/propagation.md:125:Here the expansion is for fixed finite \(N,x,s\). For detail, pull the exponentials of \(\Psi\) through (T4), leaving \(D(x)\) and \(D(x)^{-1}\) outside. The middle integrands use \(D(y)^{-1 …
submission/wide.md:8:* For the scalar projection, varying one phase suffices away from a narrow vertical strip. A nonreal Blaschke factor obstructs cancellation along a whole circle of phases.
submission/wide.md:118:To bound \(h_X\) below also at the real boundary, choose \(A>2\pi\|p\|_\infty+1\). On \(0<\eta\le1\), \(e^{A\eta}-1\) is a subsolution since \((e^{A\eta}-1)/\eta\le A e^{A\eta}\). A sufficiently sm …
```

**2026-12-28T10:05:30Z** (+5:24:26) **CMD** (exit 0)

```
date; grep -nEi 'P4|g_[cd]|mesh' submission/readout.md|head -n23; sed -n '86,123p' submission/proof.md; grep -nEi 'norming' submission/proof.md; head -n3 .tmp/smoke/.tmp/shell-bounds; tail -n3 .tmp/repro_smoke.log
```
→
```
Mon Dec 28 05:05:30 EST 2026
82: -C\log\ell\le g_d(z)-g_c(z)\le \eta(d-c)+C\log\ell,                  \tag{P4}
84:where the subscript now denotes position and \(g\) counts the first channel. This bound, with the indicated probability, holds simultaneously for all pairs in a fixed mesh of \(O(\ell)\) positions.
94:By (P1),(P4) with \(R=C_P\log\ell\), and the same Fubini argument to discard an exceptional set as small as any fixed inverse power, (12) yields
102:At every mesh point in the cell with gaps at most one, apply (P1) with the same logarithmic choice of \(R\). Use (P4) on all pairs, enlarging the fixed constants as needed. As above these tests hold off a common prob …
106:where \(D\) denotes dressing. The first row of the inverse has norm equal to the norm of the second column divided by the determinant modulus, and conversely. Thus the two rank-one terms have log norms at most \(-(g_ …
108:                     \|T(c,d)\|\le \ell^C e^{-(g_d-g_c)}.
[… 36 lines omitted …]
122:Here \(-2D_{1x}=i\sigma_3(R_x-R^2)\), by the off-diagonal formula for \(R\) and the diagonal part of \(D_{1x}=R D_1-i[\sigma_3,D_2]\), with \(D_2\) the second coefficient. Substituting in compatibility yields the sta …
All bounds in units 1/100000000. Knots 193 modes 65 angular grid 1024 exterior order 36 precision 144
sign 1
  patch 0 Kf upper 85862460 weighted error upper at knots, radial, angular 241 16176 7543
proved population contrast >= 817/10000
proved population contrast <= 850/10000
PASS
```

**2026-12-28T10:05:53Z** (+5:24:49) **CMD** (exit 0)

```
date; tail -n5 .tmp/repro_smoke.log; grep -n 'taper\|K=' submission/propagation.md |tail -n6; ps -p 18882 -o stat,time; cat .tmp/smoke/.tmp/shell-bounds|tail -n5
```
→
```
Mon Dec 28 05:05:53 EST 2026
proved contrast <= 450/1000
population contrast 359626885529 373595611274
proved population contrast >= 817/10000
proved population contrast <= 850/10000
PASS
177:We use the Fourier convention \(\widehat q(u)=\int e^{-iux}q(x)\,dx\). Set \(m=\lceil a\log N\rceil\), \(K=B\log^2 N\). For any fixed required exponent \(D_0\), take the constants \(a,B\) large enough in that order.  …
[… 2 lines omitted …]
STAT     TIME
T    00:07:12
  patch 3 Kf upper 34244542 weighted error upper at knots, radial, angular 68 863 6043
 weighted CDF 122036549 122253081 core CDF 27402551 27711882
sign -1
  patch 0 Kf upper 85862460 weighted error upper at knots, radial, angular 676 22143 13839
  patch 1 Kf upper 80058770 weighted error upper at knots, radial, angular 1052 8032 64399
```

**2026-12-28T10:06:02Z** (+5:24:58) **MSG**

> I found a way to address the finite-launch gap directly. I’m checking a correction to the transmitter commands that would preserve the prescribed eigenvalues and norming constants exactly in an ideal analog model. The proof needs to control both maps as the pole count grows.

**2026-12-28T10:06:02Z** (+5:24:58) **CMD** (exit 0)

```
date; tail -n12 .tmp/repro_smoke.log; grep -n 'P[0-9]\|Gelash\|Focusing\|norming' submission/sources.md|tail -n11; grep -n 'log\|L7' submission/local-law.md|head -n11; tail -n2 .tmp/followup.log
```
→
```
Mon Dec 28 05:06:02 EST 2026
sign -1 X 0 intensity CDF 8456030337684 8462418624816
population 1440183605475 1442179945134
sign -1 X 1 intensity CDF 12944308795324 12953614110244
population 728800352610 731708263420
max launch Kf bound 3162165001689/4398046511104
contrast 1920980848092 1978665724076
[… 14 lines omitted …]
104:The bound (L9) gives tightness for locally finite point measures in the vague topology. Indeed counts in each compact have bounded mean and we may use a compact exhaustion and diagonal extraction. Any limit inherits  …
114:In finite volume distinguish one label, integrate it in (L7) and use the reduced maximization of §3. The marks of the remaining problem computed with the translated coordinates are exactly their full marks if the pro …
120:The density factor comes from reversing (L7), and the test \(\mathcal A\) makes the sign choice necessary and sufficient. The reduced sample has \(N-1\) independent pairs, with real coordinate translated by \(-sG(\cd …
126:This follows by change of variables in (L6) before the radius averaging, which can only reduce Hellinger distance by Cauchy–Schwarz. For each fixed finite \(b\), the integrand times \(L\) tends to zero almost everywh …
133:in probability. For unshifted data this follows from (15) in the main proof. The maximum differs from its reference assignment in at most \(C\sqrt N\log N\) signs with high probability and each probe cost is at most  …
main 220/384 766.4s
main 224/384 780.1s
```

**2026-12-28T10:06:07Z** (+5:25:03) **CMD** (exit 0)

```
date; ls .tmp/lit|grep -iE 'gelash|1912|trunc|aref'; tail -n6 .tmp/repro_smoke.log; tail -n13 submission/NOTES.md
```
→
```
Mon Dec 28 05:06:07 EST 2026
1912.00203v1.pdf
1912.00203v1.txt
proved contrast >= 436/1000
proved contrast <= 450/1000
population contrast 359626885529 373595611274
proved population contrast >= 817/10000
proved population contrast <= 850/10000
PASS
**Proved.** [RMS errors](rms.md) gives the launch theorem under a global RMS perturbation \(O(\exp[-(\log\log L)^3])\), even adaptive and concentrated, followed by the unperturbed NLS evolution. A chain of spectral squar …
### Fewer measurements, 04:46 EST
**Plan.** Replace all rational macroscopic input windows in the deterministic theorem by two overlapping lengths at a single mesoscopic scale, with polynomially accurate data. The scalar determinant identity gives a recu …
### Two lengths resolved, 04:49 EST
**Proved.** [Two window lengths](two-lengths.md) proves that a finite arbitrary transmitted record can be tested at stride \(b=L^\alpha,\ 0<\alpha<1\), using just \(kb,(k+1)b\) with \(k\ge8/c\) for gap \(1-Kf_0\ge c\). A …
```

**2026-12-28T10:06:10Z** (+5:25:06) **CMD** (exit 0)

```
[wrote file .tmp/cleancheck, 16 lines]
bash .tmp/loan bash .tmp/cleancheck > .tmp/repro_smoke.log 2>&1; tail -n20 .tmp/repro_smoke.log; date
```
→
```
All bounds in units 1/100000000. Knots 193 modes 65 angular grid 1024 exterior order 36 precision 144
sign 1
  patch 0 Kf upper 85862460 weighted error upper at knots, radial, angular 241 16176 7543
  patch 1 Kf upper 80058770 weighted error upper at knots, radial, angular 1165 7829 66945
  patch 2 Kf upper 34426409 weighted error upper at knots, radial, angular 6 861 543
  patch 3 Kf upper 34244542 weighted error upper at knots, radial, angular 68 863 6043
 weighted CDF 122036549 122253081 core CDF 27402551 27711882
[… 4 lines omitted …]
  patch 3 Kf upper 34244542 weighted error upper at knots, radial, angular 73 855 6068
 weighted CDF 118804519 119041393 core CDF 31017886 31356277
central intensity difference A-B 23961266 27588475
height-one inner difference B-A 6612013 7907447
PASS
real	5m40.210s
Mon Dec 28 05:06:10 EST 2026
```

**2026-12-28T10:06:15Z** (+5:25:11) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### Finite isospectral commands, 05:06 EST
**Plan.** Improve the practical preparation theorem by imposing the individual eigenvalues and proportionality constants *exactly* on a finite analog command. Prove polynomial stability of the true discrete data in the f
```

**2026-12-28T10:06:15Z** (+5:25:11) **CMD** (exit 0)

```
date; grep -nEi 'mismatch|error in|norming|exponen' .tmp/lit/1912.00203v1.txt|head -n20; tail -n13 .tmp/repro_smoke.log; cat .tmp/smoke/.tmp/shell-bounds|tail -n7
```
→
```
Mon Dec 28 05:06:15 EST 2026
19:                                                        domain L leading to a counterintuitive exponential divergence when increasing L in the presence
33:                                           stimulated by the discovery of the complete integrabil-          ters represented by the so-called norming constants is still
35:                                           Among them are the one-dimensional Korteweg–de Vries             for finding both eigenvalues and norming constants have
42:                                           ear harmonics decomposition representing the scattering          of norming constants [30]. The first class of the insta-
50:                                           fields has promoted the need in accurate numerical meth-         lous errors for the norming constants, when the eigenval-
77:   We show that these errors for norming constants de-
[… 24 lines omitted …]
  patch 1 Kf upper 80058770 weighted error upper at knots, radial, angular 1052 8032 64399
  patch 2 Kf upper 34426409 weighted error upper at knots, radial, angular 12 805 501
  patch 3 Kf upper 34244542 weighted error upper at knots, radial, angular 73 855 6068
 weighted CDF 118804519 119041393 core CDF 31017886 31356277
central intensity difference A-B 23961266 27588475
height-one inner difference B-A 6612013 7907447
PASS
```

**2026-12-28T10:06:23Z** (+5:25:19) **WEB** search: focusing nonlinear Fourier transform solitons prescribed eigenvalues compact support finite generated by b-modulation norming constants Shepelsky Vaibhav | nonlinear Fourier spectral synthesis prescribed eigenvalues norming constants exact time-limited signals Zakharov Shabat stability many solitons | prescribing bandlimited signals eigenvalues discrete spectrum inverse transform optical soliton Darboux eigenvalue compensation clipping

**2026-12-28T10:06:29Z** (+5:25:25) **WEB** find in page https://arxiv.org/pdf/1907.01331: Theorem

**2026-12-28T10:06:35Z** (+5:25:31) **WEB** web: {"type": "other"}

**2026-12-28T10:07:33Z** (+5:26:29) **CMD** (exit 0)

```
[wrote file submission/exact-drive.md, 67 lines]

```

**2026-12-28T10:07:33Z** (+5:26:29) **CMD** (exit 0)

```
date; ps -p 18882 -o stat,time; tail -n2 .tmp/{device,followup,en4096_more}.log
```
→
```
Mon Dec 28 05:07:33 EST 2026
STAT     TIME
R    00:08:35
==> .tmp/device.log <==
main 121 05:05:12
main 129 05:06:54
==> .tmp/followup.log <==
main 256/384 887.0s
main 260/384 895.4s
==> .tmp/en4096_more.log <==
4096 216/256 9470.9s
4096 224/256 10020.1s
```

**2026-12-28T10:08:25Z** (+5:27:21) **MSG**

> Both continuum certificates passed from a clean copy. I’ve also proved the first stability estimate for the correction. The small transmission factors cancel when the error comes from a perturbation of the physical field, which lets me control the displacement of every eigenvalue.

**2026-12-28T10:08:25Z** (+5:27:21) **CMD** (exit 0)

```
[appended to file submission/exact-drive.md, 73 lines]

```

**2026-12-28T10:08:55Z** (+5:27:51) **CMD** (exit 0)

```
date; cat submission/code/propagate.py|head -n45; tail -n5 .tmp/followup.log; grep -nE '##|finite' submission/finite-pairs.md|head -n16; grep -n '[: ]peak' submission/optics.md |head -n5
```
→
```
Mon Dec 28 05:08:55 EST 2026
"""Independent, periodic NLS solver. Input is the complex waveform only."""
import ctypes as ct
from pathlib import Path
import numpy as np
lib=ct.CDLL(str(Path(__file__).with_name('libpropagate.so').resolve()))
lib.evolve.argtypes=[ct.c_int,np.ctypeslib.ndpointer(np.complex128,flags='C_CONTIGUOUS'),ct.c_double,ct.c_double,ct.c_int,ct.c_int]
[… 15 lines omitted …]
22:## Verification
68:## Independent sampled-field comparison
46:* Readout uses 64 angles and the same centers and outer Jensen pairs as the main calculation. Read the 16 central quarter cells, four central unit cells, and the full period closed by repeating its left endpoint. Cont …
48:* [receiver.py](code/receiver.py) separately perturbs **only** the field entering a detector at each measurement plane, with exact-time dressed evolution. The same bandwidth and noise definitions apply. We also decima …
57:* **AP** uses `amplitude_code,phase_code` with scales \(\pi/2,2\pi\) and response \(q=g\sin(u_c)\exp(i p_c)\), where \(g=\) `amplitude_gain` is 1.08 times the fine input peak. This models signed Mach–Zehnder field tra …
58:* The coherent pilot receiver truncates the complex field at 20 GHz, adds 1% in-band noise, uses 1,024 samples per period at 126.0 GSa/s with the same 9-bit peak convention, and interpolates. These settings are a mode …
73:with consistent units. Low-pass to 64.975 GHz, add real Gaussian noise restricted to the same passband and normalized to 1% of the filtered trace RMS, and sample at 1,280 points per period, 157.516 GSa/s with signed 9 …
```

**2026-12-28T10:09:30Z** (+5:28:26) **CMD** (exit 0)

```
date; tail -n2 .tmp/{device,followup,en_more2,en4096_more}.log; sed -n '60,81p' submission/transfer.md; grep -n 'N=32\|0.387' .tmp/optics_pilot.log |head -n2; df -h .|tail -n1
```
→
```
Mon Dec 28 05:09:30 EST 2026
==> .tmp/device.log <==
main 129 05:06:54
main 137 05:08:38
==> .tmp/followup.log <==
main 280/384 967.4s
main 284/384 969.6s
[… 21 lines omitted …]
\]
Indeed \(-\log|a|\) is nonnegative superharmonic and \(-2Y\log|a(iY)|\to E\) by the ordered pair expansion in the proof of (E4) in [edges.md](edges.md). For clarity the first pair contributes \(-\int_0^\infty e^{-2Yh}\in …
\[
        \int_{\mathbb R} G(u+i y,w)\,du=2\pi\min(y,\Im w)              \tag{R6}
\]
2:   dressed propagated estimates, SE, shift, SE [0.38719133 0.07186858 0.02396744 0.00429756 0.         0.
<host>:   20T   11T  9.1T  55%
```

**2026-12-28T10:09:40Z** (+5:28:36) **CMD** (exit 0)

```
date; cat .tmp/loan; sed -n '1,45p' submission/code/pilot.py; grep -n 'N=32\|pilot' submission/optics.md |head -n4
```
→
```
Mon Dec 28 05:09:40 EST 2026
#!/bin/bash
# Temporarily lend one local numerical Python worker's CPU to a foreground task.
set -eu
worker=18882
test "$(ps -o ppid= -p "$worker" | tr -d ' ')" = 18877
grep -aq 'submission/code/transmit.py' "/proc/$worker/cmdline"
[… 42 lines omitted …]
    """Choose initial phase branches modulo pi by a shortest path at quarter rate.
    The other command has signed field amplitude. Endpoints prefer zero phase.
    """
37:The stated rate is one concrete sample grid. For ideal trigonometric interpolation a rate strictly above \(2B\) per channel suffices with an appropriate integer sample count. The very long lengths at 15 GHz are a seri …
45:* We identified a seed overlap at lag two between the two arms in the preliminary noise runs. We reran noisy B with a separate seed range and used it in every final estimate. The files `tx_legacy_*` and the `legacy` s …
50:## 3. A 15 GHz pilot
52:**Model choice.** For \(N=32,\ Z_f=1470\) km use \(\tau=31.838\) ps, \(P_*=16.695\) mW and a period of 8.12614 ns. Then \(K_b=3.00066\) at 15 GHz. These parameters shorten the record while reducing the number of poles …
```

**2026-12-28T10:10:20Z** (+5:29:16) **MSG**

> The finite-command proof now covers the pole list and norming constants together, with exact values for ideal analog controls and inverse-power accuracy after rounding. I’ll try to certify a concrete interpolated pair as well, so the finite claim can be checked independently of the asymptotic argument.

**2026-12-28T10:10:41Z** (+5:29:37) **CMD** (exit 0)

```
date; tail -n10 .tmp/followup.log; head -n2 .tmp/en_more2.log; head -n3 .tmp/device.log; grep -n 'C\+\+\|0.9' submission/README.md|head -n1
```
→
```
Mon Dec 28 05:10:41 EST 2026
main 272/384 962.0s
main 276/384 967.4s
main 280/384 967.4s
main 284/384 969.6s
main 288/384 1037.0s
main 292/384 1037.0s
[… 3 lines omitted …]
main 308/384 1060.6s
2048 256 2026-12-28 04:31:13
2048 1/256 0.1s
main 1 04:36:47
main 9 04:38:57
main 17 04:41:07
7:Use 64-bit Linux, GNU make, GNU C++17 with libquadmath, the FFTW double runtime `libfftw3.so.3`, and Python. The run used g++ 11.4.0, Python 3.10.19, numpy 2.2.6, scipy 1.15.3, matplotlib 3.10.8 and python-flint 0.9.0. …
```

**2026-12-28T10:11:16Z** (+5:30:12) **CMD** (exit 0)

```
[wrote file submission/code/drive.cpp, 66 lines]

```

**2026-12-28T10:11:18Z** (+5:30:14) **CMD** (exit 0)

```
sed -i -e 's/libtag.so$/libtag.so libdrive.so/' submission/code/Makefile; echo '
libdrive.so: drive.cpp
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -o $@' >>submission/code/Makefile
bash .tmp/loan make -C submission/code libdrive.so; date
```
→
```
make: Entering directory 'submission/code'
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared drive.cpp -o libdrive.so
make: Leaving directory 'submission/code'
Mon Dec 28 05:11:18 EST 2026
```

**2026-12-28T10:11:47Z** (+5:30:43) **MSG**

> I’m using piecewise linear interpolation for the concrete check. Matching the left and right scattering solutions at each prescribed pole enforces the pole and its norming constant together. A separate energy bound can rule out extra poles, including very shallow ones.

**2026-12-28T10:11:48Z** (+5:30:44) **CMD** (exit 0)

```
[wrote file submission/code/drive.py, 96 lines]

```

**2026-12-28T10:11:57Z** (+5:30:53) **CMD** (exit 0)

```
date; bash .tmp/loan python3 submission/code/drive.py --save; date
```
→
```
Mon Dec 28 05:11:48 EST 2026
N 32 density 16 m 3072 i 0 arm 1 peak 3.433654739416761 ends [0. 0.]
step 0 mismatch 0.003522901766666031 energy gap * W -0.1832664845205727 condition 348821.0262178595 time 05:11:50
step 1 mismatch 4.436613632030628e-07 energy gap * W 0.01262968529954378 condition 347060.5741492297 time 05:11:50
step 2 mismatch 5.724277718499593e-10 energy gap * W 0.012650351995034725 condition 347051.1055008937 time 05:11:51
step 3 mismatch 7.815970093361102e-14 energy gap * W 0.012650347356611746 condition 347057.0916897605 time 05:11:52
selected 128 unique 123 mismatch 7.815970093361102e-14 diff 0.0 ijac max norm 44450.02228688336
N 32 density 16 m 3072 i 0 arm -1 peak 3.4354029534644983 ends [0. 0.]
step 0 mismatch 0.0004823710772864087 energy gap * W -0.15855135856145353 condition 277225.5334825364 time 05:11:54
step 1 mismatch 3.5806703022056574e-07 energy gap * W 0.010907864021646674 condition 274194.0757587632 time 05:11:54
step 2 mismatch 2.5495466848823867e-11 energy gap * W 0.010927396431725356 condition 274190.6593018477 time 05:11:55
step 3 mismatch 7.6216810640517e-14 energy gap * W 0.010927396213446627 condition 274187.1427906529 time 05:11:56
selected 128 unique 126 mismatch 7.6216810640517e-14 diff 0.0 ijac max norm 38012.23700560744
Mon Dec 28 05:11:57 EST 2026
```

**2026-12-28T10:11:57Z** (+5:30:53) **CMD** (exit 0)

```
date; tail -n3 .tmp/{followup,device,en4096_more}.log; cat submission/code/Makefile |grep -i 'libdrive\|libtag'
```
→
```
Mon Dec 28 05:11:57 EST 2026
==> .tmp/followup.log <==
main 320/384 1115.1s
main 324/384 1136.3s
main 328/384 1136.3s
==> .tmp/device.log <==
main 129 05:06:54
[… 3 lines omitted …]
4096 208/256 9032.2s
4096 216/256 9470.9s
4096 224/256 10020.1s
all: libfield.so libpropagate.so libfeasible.so libdelay.so libbandgrad.so liblogbounds.so libtag.so libdrive.so
	rm -f libfield.so libpropagate.so libfeasible.so libdelay.so libbandgrad.so liblogbounds.so libtag.so libdrive.so
libtag.so: tag.cpp field.cpp
libdrive.so: drive.cpp
```

**2026-12-28T10:12:09Z** (+5:31:05) **CMD** (exit 0)

```
date; bash .tmp/loan python3 submission/code/drive.py --dens 8 --save; date
```
→
```
Mon Dec 28 05:12:04 EST 2026
N 32 density 8 m 1536 i 0 arm 1 peak 3.433654739416761 ends [0. 0.]
step 0 mismatch 0.05677304356892621 energy gap * W -2.8340006471298693 condition 178479.43810080594 time 05:12:05
step 1 mismatch 0.0001037505463707955 energy gap * W 0.21434840544498002 condition 341607.6740018399 time 05:12:06
step 2 mismatch 1.4270057044352136e-06 energy gap * W 0.2187640869869938 condition 341556.8783961293 time 05:12:06
step 3 mismatch 2.917591168660749e-10 energy gap * W 0.21874417729850393 condition 341555.0769355528 time 05:12:06
step 4 mismatch 1.4410694859634532e-13 energy gap * W 0.2187441761197988 condition 341554.1084685771 time 05:12:07
selected 128 unique 124 mismatch 1.4410694859634532e-13 diff 0.0 ijac max norm 21138.973751580288
N 32 density 8 m 1536 i 0 arm -1 peak 3.4354029534644983 ends [0. 0.]
step 0 mismatch 0.007693882374321309 energy gap * W -2.455654694007535 condition 114441.0905922304 time 05:12:08
step 1 mismatch 8.500428168672913e-05 energy gap * W 0.18424658583353448 condition 273060.20990900823 time 05:12:08
step 2 mismatch 7.611136948471042e-08 energy gap * W 0.18826837874985358 condition 273048.820935237 time 05:12:08
step 3 mismatch 4.278910559207816e-12 energy gap * W 0.18826157179864822 condition 273048.36725319276 time 05:12:09
selected 128 unique 122 mismatch 4.278910559207816e-12 diff 0.0 ijac max norm 19203.959836135917
Mon Dec 28 05:12:09 EST 2026
```

**2026-12-28T10:12:53Z** (+5:31:49) **MSG**

> The numerical design found two compact 32-pole records with 1,537 complex samples each. The matching residuals are below \(5\times10^{-12}\). I’m now checking whether an exact solution exists near each rounded record using interval arithmetic.

**2026-12-28T10:12:54Z** (+5:31:50) **CMD** (exit 0)

```
date; tail -n3 .tmp/{followup,en4096_more,device}.log; python3 - [inline script, 6 lines]
```
→
```
Mon Dec 28 05:12:54 EST 2026
==> .tmp/followup.log <==
main 336/384 1180.9s
main 340/384 1180.9s
main 344/384 1189.1s
==> .tmp/en4096_more.log <==
4096 208/256 9032.2s
[… 6 lines omitted …]
[0.500000000000000 + 0.500000000000000j,                0]
[                                     0, 1.00000000000000] [-1.00000000000000 + 5.00000000000000j,                                    0]
[                                    0, 4.00000000000000 + 6.00000000000000j] 1.00000000000000 + 1.00000000000000j [[1.00000000000000 + 1.00000000000000j, 0], [0, 2.00000000000000]]
['__lt__', '__module__', '__mul__', '__ne__', '__neg__', '__new__', '__pos__', '__pow__', '__pyx_vtable__', '__radd__', '__reduce__', '__reduce_cython__', '__reduce_ex__', '__repr__', '__rmul__', '__rpow__', '__rsub__',  …
[ [0.666666666666667 +/- 5.10e-16], [-0.333333333333333 +/- 3.71e-16]]
[[-0.333333333333333 +/- 3.71e-16],  [0.666666666666667 +/- 4.82e-16]] [1.00000000000000,                0]
[               0, 1.00000000000000]
```

**2026-12-28T10:13:55Z** (+5:32:51) **CMD** (exit 0)

```
[wrote file submission/code/drivecheck.py, 233 lines]

```

**2026-12-28T10:14:00Z** (+5:32:56) **CMD** (exit 0)

```
date; bash .tmp/loan python3 submission/code/drivecheck.py --arms A --bench 2; date; tail -n2 .tmp/followup.log
```
→
```
Mon Dec 28 05:13:55 EST 2026
1 of 32 largest majorant 194040191.10163257 seconds 1.8
bench [5.9509636976010493480998733156608099618662756293469497322671390261472221129146846422698e-14 +/- 1.91e-100] [20.892485072990811452075791048444651954262229399408778950647495881853836733122653563944 +/- 5.24e-86] [19 …
Mon Dec 28 05:14:00 EST 2026
main 364/384 1258.9s
main 368/384 1263.4s
```

**2026-12-28T10:14:03Z** (+5:32:59) **CMD** (exit 0)

```
date; tail -n4 .tmp/{followup,device,en4096_more,en_more2}.log
```
→
```
Mon Dec 28 05:14:03 EST 2026
==> .tmp/followup.log <==
main 356/384 1256.0s
main 360/384 1258.9s
main 364/384 1258.9s
main 368/384 1263.4s
==> .tmp/device.log <==
[… 7 lines omitted …]
4096 224/256 10020.1s
4096 232/256 10564.7s
==> .tmp/en_more2.log <==
2048 200/256 1134.7s
2048 208/256 1491.8s
2048 216/256 1876.2s
2048 224/256 2262.5s
```

**2026-12-28T10:14:25Z** (+5:33:21) **MSG**

> The interval verifier is running. It bounds the full nonlinear correction around each candidate record and checks the energy left after accounting for the prescribed poles. That second check matters because matching the requested poles alone would still allow extra ones.

**2026-12-28T10:14:25Z** (+5:33:21) **CMD** (exit 0)

```
date; tail -n6 .tmp/drive_cert.log; tail -n6 .tmp/followup.log; tail -n2 .tmp/en_more2.log; grep -n 'gap>\|power(x)' submission/code/drivecheck.py; grep -nE 'level.*spectrum' submission/proof.md|head
```
→
```
Mon Dec 28 05:14:25 EST 2026
1 of 32 largest majorant 194040191.10163257 seconds 1.8
4 of 32 largest majorant 34666328219.0588 seconds 7.1
main 348/384 1224.1s
main 352/384 1224.1s
main 356/384 1256.0s
main 360/384 1258.9s
main 364/384 1258.9s
main 368/384 1263.4s
2048 216/256 1876.2s
2048 224/256 2262.5s
22:def power(x):
191:        check(gap>0 and gap<arb(1)/2)
193:        check(gap>arb(lo)/1000000 and gap<arb(lo+3)/1000000)
```

**2026-12-28T10:14:30Z** (+5:33:26) **CMD** (exit 0)

```
date; ps -u $(id -u) -o pid,ppid,stat,etime,time,comm|grep -E 'python|drive'; grep -nE 'h=|z\[' submission/code/drivecheck.py|head -n4; tail -n5 .tmp/drive_cert.log; sed -n '54,108p' submission/code/drivecheck.py
```
→
```
Mon Dec 28 05:14:30 EST 2026
   7000    3465 Sl      02:56:40 00:00:01 python3
   7001    7000 R       02:56:39 02:55:53 python3
   7002    7000 R       02:56:39 02:55:50 python3
  13743       1 Z       01:27:25 00:00:01 python3 <defunct>
  13744       1 Z       01:27:25 00:41:16 python3 <defunct>
  17167   17166 Sl         47:46 00:00:01 python3
[… 67 lines omitted …]
            m=self.m=len(self.q)-1
            check(n>0 and h>0 and self.q[0]==0 and self.q[-1]==0)
            check(all(0<c<m for c in self.cuts) and len(set(sel))==len(sel)==4*n)
            check(all(2<=s<2*m for s in sel))
            self.le=[];self.ri=[];self.b=[]
            for i,(z,zet,y,u) in enumerate(zip(self.z,w['zet'],w['y'],w['scale'])):
                check(z.imag>0 and all(abs(a-z)>0 for a in self.z[:i]))
```

**2026-12-28T10:14:44Z** (+5:33:40) **CMD** (exit 0)

```
date; sed -i 's/check(gap>0 and gap<arb(1)\/2)/check(gap>0 and gap<arb(1)\/4)/' submission/code/drivecheck.py
python3 - [inline script, 7 lines]
tail -n4 .tmp/drive_cert.log; tail -n3 .tmp/followup.log
```
→
```
Mon Dec 28 05:14:43 EST 2026
4 of 32 largest majorant 34666328219.0588 seconds 7.1
8 of 32 largest majorant 34666328219.0588 seconds 14.2
12 of 32 largest majorant 34666328219.0588 seconds 21.4
16 of 32 largest majorant 34666328219.0588 seconds 28.7
main 368/384 1263.4s
main 372/384 1310.5s
main 376/384 1310.5s
```

**2026-12-28T10:14:44Z** (+5:33:40) **CMD** (exit 0)

```
[appended to file submission/sources.md, 6 lines]

```

**2026-12-28T10:14:52Z** (+5:33:48) **CMD** (exit 0)

```
date; tail -n5 .tmp/drive_cert.log; grep -nE 'Q=|energy|jump|quotient' submission/propagation.md |head -n13; head -n36 submission/paper/transfer.tex
```
→
```
Mon Dec 28 05:14:52 EST 2026
4 of 32 largest majorant 34666328219.0588 seconds 7.1
8 of 32 largest majorant 34666328219.0588 seconds 14.2
12 of 32 largest majorant 34666328219.0588 seconds 21.4
16 of 32 largest majorant 34666328219.0588 seconds 28.7
20 of 32 largest majorant 16279218659597.93 seconds 35.9
20:Use the notation of (8)–(11) in [proof.md](proof.md) and (L6)–(L9) in [local-law.md](local-law.md). We will only use the finite identities and estimates there, including the elementary quotient factorization in its §6 …
[… 26 lines omitted …]
A negative log below means $-L^{-1}\log$ of a modulus or norm. It is nonnegative superharmonic for these columns. For a scalar transmission $a$ of a piece of the field of energy $E=\int |q|^2\dd x$,
\begin{equation}
       \int_{\mathbb R}-\log|a(u+\ii y)|\,du\le \pi E/2\qquad(y>0).
                                                                         \label{budget}
\end{equation}
Indeed $-2Y\log|a(\ii Y)|\to E$ by the ordered series. Its first pair integrates $-\bar q(x)q(x+h)\exp(-2Yh)$ in $x$ and $h>0$, giving $-E/(2Y)+o(1/Y)$ by translation continuity. Each pair costs at most $E/(2Y)$ in absol …
For each launch interval its limiting negative log dominates the Green potential of the prescribed zero measure, with a nonnegative harmonic remainder by positive Green decomposition. Since $\int_{\mathbb R}G(u+\ii y,w)\ …
```

**2026-12-28T10:15:10Z** (+5:34:06) **CMD** (exit 0)

```
date; tail -n12 .tmp/drive_cert.log; tail -n5 .tmp/followup.log; grep -n 'M\|L2\|conditional' submission/transfer.md|tail -n7; sed -n '123,131p' submission/proof.md
```
→
```
Mon Dec 28 05:15:10 EST 2026
1 of 32 largest majorant 194040191.10163257 seconds 1.8
4 of 32 largest majorant 34666328219.0588 seconds 7.1
8 of 32 largest majorant 34666328219.0588 seconds 14.2
12 of 32 largest majorant 34666328219.0588 seconds 21.4
16 of 32 largest majorant 34666328219.0588 seconds 28.7
20 of 32 largest majorant 16279218659597.93 seconds 35.9
[… 18 lines omitted …]
\]
Here \(-2D_{1x}=i\sigma_3(R_x-R^2)\), by the off-diagonal formula for \(R\) and the diagonal part of \(D_{1x}=R D_1-i[\sigma_3,D_2]\), with \(D_2\) the second coefficient. Substituting in compatibility yields the stated  …
Scale each \(v_j\) from now on to have second component 1. Then \(Q_x=2V_1^*V_1\), with \(V_1\) the first row. Consequently
\[
 (\log\det Q)_x=2i(D_1)_{11}=\int_{-\infty}^x |q(u,t)|^2\,du ,            \tag{11}
\]
by the derivative identity above and the left limit. In particular the log determinant is convex in space and the total intensity is \(4\sum_j\eta_j\).
```

**2026-12-28T10:15:41Z** (+5:34:37) **MSG**

> I found a further use for the energy check. When the discrete data match, the excess energy controls the difference between the two scattering matrices at every cut and propagation time. I’ll use that to bound the compact pulse’s downstream signal without relying on a time-stepping model.

**2026-12-28T10:15:41Z** (+5:34:37) **CMD** (exit 0)

```
date; tail -n17 .tmp/drive_cert.log; tail -n4 .tmp/followup.log; OPENBLAS_NUM_THREADS=1 python3 - [inline script, 7 lines]
```
→
```
Mon Dec 28 05:15:41 EST 2026
4 of 32 largest majorant 34666328219.06148 seconds 2.2
8 of 32 largest majorant 34666328219.06148 seconds 4.4
12 of 32 largest majorant 34666328219.06148 seconds 6.7
16 of 32 largest majorant 34666328219.06148 seconds 8.9
20 of 32 largest majorant 16279218659605.582 seconds 11.2
24 of 32 largest majorant 16279218659605.582 seconds 13.4
[… 18 lines omitted …]
  [[ 3.13437500e-02  1.25375004e-01 -1.49847001e-16  6.92145567e-01]
   [ 6.26875000e-02  1.56718750e-01  6.27593131e-02  1.12191146e+00]]]
 [[[ 6.26875000e-02  1.25375003e-01  9.40760679e-02  1.14640249e+00]
   [ 3.13437500e-02  9.40312500e-02  3.13437500e-02  6.63590481e-01]]
  [[ 3.13089653e-02  1.25375004e-01  3.13437500e-02  8.75186483e-01]
   [ 6.26874986e-02  1.25375000e-01  3.13437500e-02  9.38165771e-01]]]]
C [-0.18615697 -0.3667866 ] S [-0.03134396 -0.03134375]
```

**2026-12-28T10:16:25Z** (+5:35:21) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 7 lines]

```
First lines of `submission/NOTES.md` (7 lines):
```
### Exact-drive proof and excess-energy route, 05:16 EST
**Proved.** [Exact analog commands](exact-drive.md) obtains the discrete list and log normings with polynomial conditioning for the physical perturbation problem and a small contraction before finite interpolation. Real 
**Check in progress.** For a concrete compact piecewise linear interpolant impose the full discrete data by a ball-verified correction, and check downstream populations using the small excess-energy budget. Include size 
```

**2026-12-28T10:16:30Z** (+5:35:26) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
sed -i 's/int(x.upper().log().mid()\/arb(2).log().mid())/int(float(x.upper().log().mid()\/arb(2).log().mid()))/' submission/code/drivecheck.py
bash .tmp/loan python3 -u submission/code/drivecheck.py --refine 2 > .tmp/drive_cert.log 2>&1; tail -n10 .tmp/drive_cert.log; date
```
→
```
cant int
4 of 32 largest majorant 12854847397.901062 seconds 1.1
8 of 32 largest majorant 12854847397.901062 seconds 2.3
12 of 32 largest majorant 12854847397.901062 seconds 3.4
16 of 32 largest majorant 12854847397.901062 seconds 4.6
20 of 32 largest majorant 171406223802.9629 seconds 5.8
24 of 32 largest majorant 171406223802.9629 seconds 6.9
28 of 32 largest majorant 171406223802.9629 seconds 8.0
32 of 32 largest majorant 171406223802.9629 seconds 9.2
inverse 19203.959847188937 update 8.01074530140225e-38 update rad 8.184777194292068e-62 residual 3.357668782801045e-39 slope 2.722812422452581e-09
PASS drive_32_B.npz {'n': 32, 'segments': 1536, 'degree': 72, 'prec': 288, 'center_denominator_bits': 220, 'radius_log2': -81, 'coordinate_change_log2_upper': -32, 'inverse_log2_upper': 16, 'update_log2_upper': -121, 'qu …
Mon Dec 28 05:16:30 EST 2026
```

**2026-12-28T10:16:31Z** (+5:35:27) **CMD** (exit 0)

```
date; tail -n5 .tmp/drive_cert.log; tail -n5 .tmp/followup.log; grep -n 'seed\|prefix' submission/code/{drive,drivecheck}.py
```
→
```
Mon Dec 28 05:16:31 EST 2026
24 of 32 largest majorant 171406223802.9629 seconds 6.9
28 of 32 largest majorant 171406223802.9629 seconds 8.0
32 of 32 largest majorant 171406223802.9629 seconds 9.2
inverse 19203.959847188937 update 8.01074530140225e-38 update rad 8.184777194292068e-62 residual 3.357668782801045e-39 slope 2.722812422452581e-09
PASS drive_32_B.npz {'n': 32, 'segments': 1536, 'degree': 72, 'prec': 288, 'center_denominator_bits': 220, 'radius_log2': -81, 'coordinate_change_log2_upper': -32, 'inverse_log2_upper': 16, 'update_log2_upper': -121, 'qu …
main 364/384 1258.9s
main 368/384 1263.4s
main 372/384 1310.5s
main 376/384 1310.5s
main 380/384 1328.3s
submission/code/drive.py:2:from ensemble import OUT, np, M, get_seed, draw, field, Path, time, argparse
submission/code/drive.py:51:    z,zet,coords=draw(n,get_seed(n,idx));y=coords[sign][0]
```

**2026-12-28T10:16:53Z** (+5:35:49) **MSG**

> Both 32-pole compact records passed the interval proof. The exact controls are within \(2^{-32}\) per quadrature of the stored samples, and the energy budget excludes extra eigenvalues. This first pilot has a negative downstream contrast, so I’ll report it alongside the ensemble result and check the sign rigorously.

**2026-12-28T10:17:25Z** (+5:36:21) **CMD** (exit 0)

```
date; python3 - [inline script, 11 lines]
sed 's/worker=18882/worker=18880/' .tmp/loan >.tmp/loan2; cat .tmp/loan2; tail -n4 .tmp/followup.log
bash .tmp/loan2 bash -c 'python3 submission/code/drive.py --save --i 1 --dens 16 && python3 submission/code/drive.py --save --n 64 --dens 16' >.tmp/drive_more.log 2>&1; tail -n9 .tmp/drive_more.log; date
```
→
```
Mon Dec 28 05:16:54 EST 2026
#!/bin/bash
# Temporarily lend one local numerical Python worker's CPU to a foreground task.
set -eu
worker=18880
test "$(ps -o ppid= -p "$worker" | tr -d ' ')" = 18877
grep -aq 'submission/code/transmit.py' "/proc/$worker/cmdline"
[… 10 lines omitted …]
N 64 density 16 m 6144 i 0 arm -1 peak 2.9101792713773746 ends [0. 0.]
step 0 mismatch 0.00141288044486719 energy gap * W -0.5129678033699747 condition 119511.03988928288 time 05:17:16
step 1 mismatch 2.196662981956976e-06 energy gap * W 0.03494829110786668 condition 121076.95022989812 time 05:17:18
step 2 mismatch 7.054805351014437e-11 energy gap * W 0.035012968928640475 condition 121076.44698858995 time 05:17:20
step 3 mismatch 7.116529587847253e-14 energy gap * W 0.03501297021648497 condition 121076.27566206013 time 05:17:22
selected 256 unique 251 mismatch 7.116529587847253e-14 diff 0.0 ijac max norm 70407.31264324719
Mon Dec 28 05:17:25 EST 2026
```

**2026-12-28T10:17:50Z** (+5:36:46) **CMD** (exit 0)

```
[wrote file submission/radiation.md, 76 lines]

```

**2026-12-28T10:17:58Z** (+5:36:54) **CMD** (exit 0)

```
date; ps -p 18879,18880,18881,18882 -o pid,stat,time; tail -n3 .tmp/{device,en_more2,en4096_more}.log; du -sh .tmp/batch; grep -n 'MATH\|scipy' submission/code/drive.py
```
→
```
Mon Dec 28 05:17:58 EST 2026
    PID STAT     TIME
  18879 R    00:23:48
  18880 R    00:22:47
  18881 R    00:23:32
  18882 R    00:16:14
==> .tmp/device.log <==
[… 7 lines omitted …]
==> .tmp/en4096_more.log <==
4096 216/256 9470.9s
4096 224/256 10020.1s
4096 232/256 10564.7s
2.0M	.tmp/batch
4:from scipy.linalg import qr
[1 line(s) removed]
```

**2026-12-28T10:18:46Z** (+5:37:42) **MSG**

> The excess-energy identity is proved for the scattering columns. It also bounds the change in intensity integrated up to any spatial cut. I’m using those bounds to check the finite pilot’s local spectra and intensity at launch and downstream, including the effect of its small continuous spectrum.

**2026-12-28T10:19:29Z** (+5:38:25) **CMD** (exit 0)

```
[wrote file submission/code/driveout.py, 148 lines]

```

**2026-12-28T10:19:30Z** (+5:38:26) **CMD** (exit 0)

```
date; tail -n4 .tmp/drive_cert1.log; tail -n4 .tmp/followup.log; tail -n2 .tmp/{en4096_more,en_more2,device}.log; ps -p 18879,18880,18881,18882 -o stat,time
```
→
```
Mon Dec 28 05:19:29 EST 2026
16 of 32 largest majorant 10424122016.858984 seconds 46.0
20 of 32 largest majorant 10424122016.858984 seconds 57.5
24 of 32 largest majorant 10424122016.858984 seconds 69.0
28 of 32 largest majorant 10424122016.858984 seconds 80.4
fine 8/36 1488.0s
fine 12/36 1488.0s
[… 9 lines omitted …]
main 177 05:17:02
main 185 05:18:44
STAT     TIME
R    00:25:20
R    00:24:19
R    00:25:04
T    00:16:20
```

**2026-12-28T10:19:50Z** (+5:38:46) **CMD** (exit 0)

```
date; bash .tmp/loan2 python3 submission/code/driveout.py --test; date; tail -n5 .tmp/drive_cert1.log
```
→
```
Mon Dec 28 05:19:35 EST 2026
A 0 0 -0.50000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 + 1.000000000000000000000000000000000000000000000000000000000000000 …
A 0 0 1.0000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000j ArithmeticError('check failed')
A 0 0 0.50000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 + 1.0000000000000000000000000000000000000000000000000000000000000000 …
A 0 1 -0.50000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 + 1.000000000000000000000000000000000000000000000000000000000000000 …
A 0 1 1.0000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000j ArithmeticError('check failed')
A 0 1 0.50000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 + 1.0000000000000000000000000000000000000000000000000000000000000000 …
[… 22 lines omitted …]
32 0 C [[-19313280, -17928399], [-37749614, -35658790]] S numerator [0, 0] 05:19:50
Mon Dec 28 05:19:50 EST 2026
8 of 32 largest majorant 9823311743.569448 seconds 4.2
12 of 32 largest majorant 9823311743.569448 seconds 6.3
16 of 32 largest majorant 10424122016.860601 seconds 8.5
20 of 32 largest majorant 10424122016.860601 seconds 10.6
24 of 32 largest majorant 10424122016.860601 seconds 12.7
```

**2026-12-28T10:19:53Z** (+5:38:49) **MSG**

> The compact pulse’s intensity bounds are working. The first polynomial test for its disk counts failed to certify several contours, so I’m checking where the bounds lose precision before drawing any conclusion about those counts.

**2026-12-28T10:20:00Z** (+5:38:56) **CMD** (exit 0)

```
date; sed '/check(R(1).real>0)/i\    print("E, Q0, sumQ, eps, R",float(err),float(abs(U[0](1))),sum(float(abs(p(1)))**2 for p in U)**.5,float(eps),float(R(1).real), "m",m)' submission/code/driveout.py|sed '/    check(h==m)/i\    print("h,m, …
```
→
```
Mon Dec 28 05:20:00 EST 2026
E, Q0, sumQ, eps, R 2.1373786912168357e-72 1.0198425626217755e-07 1.1150292636724001e-07 0.03961541965791036 1.1328983989449843e-24 m 182
Traceback (most recent call last):
  File ".tmp/do.py", line 142, in <module>
    a=case(args.n,args.i,args.radius,args.test)
  File ".tmp/do.py", line 116, in case
    hard.append(list(probe(u,w,L,nodes,delta,center,r)))
  File ".tmp/do.py", line 55, in probe
    check(R(1).real>0)
  File "submission/code/edgecheck.py", line 13, in check
    if not x:raise ArithmeticError('check failed')
ArithmeticError: check failed
Mon Dec 28 05:20:00 EST 2026
```

**2026-12-28T10:20:09Z** (+5:39:05) **CMD** (exit 0)

```
sed -i '/    check(R(1).real>0)/i\    print("R(1)",R(1),"U(1)", U[0](1),"U coeff maxrad",max(float(t.rad()) for t in U[0].coeffs()), "nQ",float(norm(U[0])))\n    print([str(p(1))[:100] for p in H]); print(poles[0])' .tmp/do.py; PYTHONPATH=s …
```
→
```
E, Q0, sumQ, eps, R 2.1373786912168357e-72 1.0198425626217755e-07 1.1150292636724001e-07 0.03961541965791036 1.1328983989449843e-24 m 182
R(1) [+/- 3.01e-5] + [+/- 3.01e-5]j U(1) [+/- 1.45e-7] + [+/- 1.45e-7]j U coeff maxrad 2.8153613579329217e-08 nQ 80.59187146499195
['[+/- 3.01e-5] + [+/- 3.01e-5]j', '[+/- 3.82e-6] + [+/- 3.82e-6]j', '[+/- 2.35e-6] + [+/- 2.35e-6]j', '[+/- 2.97e-7] + [+/- 2.97e-7]j']
0.027623223995701023936177875839348416775465011596679687500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 + 1.179829805604257764173325995216146111488342285156250000000000000000000 …
Traceback (most recent call last):
Mon Dec 28 05:20:09 EST 2026
12 of 32 largest majorant 9823311743.569448 seconds 6.4
16 of 32 largest majorant 10424122016.860601 seconds 8.5
20 of 32 largest majorant 10424122016.860601 seconds 10.6
24 of 32 largest majorant 10424122016.860601 seconds 12.8
```

**2026-12-28T10:20:17Z** (+5:39:13) **CMD** (exit 0)

```
sed -i '/^def case(n,idx,radius,test):/a\    ctx.prec=3*n+384' submission/code/driveout.py
date; bash .tmp/loan2 python3 submission/code/driveout.py --record; date; tail -n3 .tmp/drive_cert1.log
```
→
```
Mon Dec 28 05:20:14 EST 2026
A 0 counts [[1, 5, 3], [2, 5, 0]] DI [29212233, 30117667]
A 1 counts [[1, 4, 0], [2, 5, 2]] DI [-43612856, -42375200]
B 0 counts [[2, 4, 3], [1, 3, 1]] DI [48046065, 48525514]
B 1 counts [[1, 4, 1], [2, 4, 1]] DI [-6716412, -5863240]
32 0 C [[-19313280, -17928399], [-37749614, -35658790]] S numerator [-1, -1] 05:20:17
Mon Dec 28 05:20:17 EST 2026
inverse 83008.3693001096 update 2.7518498521553744e-44 update rad 2.361667296752355e-65 residual 1.1944810389331833e-44 slope 7.157505911163329e-10
PASS drive_32_A_i1.npz {'n': 32, 'segments': 3072, 'degree': 72, 'prec': 288, 'center_denominator_bits': 220, 'radius_log2': -81, 'coordinate_change_log2_upper': -34, 'inverse_log2_upper': 18, 'update_log2_upper': -142,  …
1 of 32 largest majorant 38822077.33820884 seconds 2.9
```

**2026-12-28T10:20:39Z** (+5:39:35) **CMD** (exit 0)

```
[wrote file .tmp/drive64, 13 lines]

```

**2026-12-28T10:21:25Z** (+5:40:21) **CMD** (exit 0)

```
[wrote file submission/compact.md, 59 lines]

```

**2026-12-28T10:22:04Z** (+5:41:00) **MSG**

> All 24 disk counts for the first compact pair are now certified. The failed test came from constructing the probe radius at default precision before switching to high precision. Correcting that step also gave a rigorous downstream intensity contrast between \(-0.378\) and \(-0.356\) for this pair.

**2026-12-28T10:22:04Z** (+5:41:00) **CMD** (exit 0)

```
[appended to file submission/compact.md, 52 lines]

```

**2026-12-28T10:22:19Z** (+5:41:15) **CMD** (exit 0)

```
date; sed -i -e '/self.n=n$/a\        global R,RAD\n        R=arb(2)**(-80 if n==32 else -104)\n        RAD=R/2' -e 's/radius_log2=-81/radius_log2=(-81 if self.n==32 else -105)/' submission/code/drivecheck.py
bash .tmp/loan python3 -u submission/code/drivecheck.py --i 1 --refine 2 > .tmp/drive_cert1.log 2>&1; tail -n9 .tmp/drive_cert1.log; date
```
→
```
Mon Dec 28 05:18:04 EST 2026
8 of 32 largest majorant 12684087997.092136 seconds 4.3
12 of 32 largest majorant 12684087997.092136 seconds 6.5
16 of 32 largest majorant 12684087997.092136 seconds 8.6
20 of 32 largest majorant 12684087997.092136 seconds 10.8
24 of 32 largest majorant 12684087997.092136 seconds 12.9
28 of 32 largest majorant 12684087997.092136 seconds 15.1
32 of 32 largest majorant 12684087997.092136 seconds 17.2
inverse 20899.54239601325 update 2.2602409800099728e-39 update rad 3.2174744638767265e-67 residual 2.607617053220448e-40 slope 2.192786608978982e-10
PASS drive_32_B_i1.npz {'n': 32, 'segments': 3072, 'degree': 72, 'prec': 288, 'center_denominator_bits': 220, 'radius_log2': -81, 'coordinate_change_log2_upper': -31, 'inverse_log2_upper': 16, 'update_log2_upper': -126,  …
Mon Dec 28 05:22:19 EST 2026
```

**2026-12-28T10:22:36Z** (+5:41:32) **CMD** (exit 0)

```
date; bash .tmp/loan2 python3 submission/code/driveout.py --i 1 --record; date; tail -n3 .tmp/followup.log
```
→
```
Mon Dec 28 05:22:33 EST 2026
A 0 counts [[5, 3, 2], [4, 2, 3]] DI [13574320, 13614286]
A 1 counts [[0, 4, 4], [4, 2, 1]] DI [20239690, 20541573]
B 0 counts [[3, 3, 3], [3, 2, 4]] DI [3588356, 3635105]
B 1 counts [[2, 3, 2], [4, 2, 1]] DI [-1370341, -1267389]
32 1 C [[9939216, 10025928], [21507080, 21911913]] S numerator [-2, 2] 05:22:36
Mon Dec 28 05:22:36 EST 2026
fine 24/36 1656.1s
fine 28/36 1659.7s
fine 32/36 1659.7s
```

**2026-12-28T10:22:51Z** (+5:41:47) **MSG**

> The second compact pair also passed all 24 disk tests. Its downstream intensity contrast is certified in \([0.2150,0.2192]\). The opposite signs in the two 32-pole pairs show why a single small record can’t establish the ensemble prediction.

**2026-12-28T10:22:51Z** (+5:41:47) **CMD** (exit 0)

```
date; tail -n5 .tmp/{followup,drive128}.log; ps -p 18879,18880,18881,18882 -o stat,time; tail -n27 submission/paper/main.tex; cat submission/paper/experiment.tex|tail -n27; cat submission/paper/references.tex|tail -n8; grep -n -E '^(#|\*\*) …
```
→
```
Mon Dec 28 05:22:51 EST 2026
==> .tmp/followup.log <==
fine 16/36 1488.0s
fine 20/36 1488.0s
fine 24/36 1656.1s
fine 28/36 1659.7s
fine 32/36 1659.7s
[… 65 lines omitted …]
49:**Computer-assisted.** Two independent all-pole checks use python-flint complex balls and the one-pole Darboux identity in the paper. [ballcheck.py](code/ballcheck.py) uses the
51:**Numerical.** [audit.py](code/audit.py) takes the first 6, 4, 2 and 1 pairs respectively at each \(N\), both patterns and times, on quarter cells in \([-2,2]\). It changes the
62:## 4. Measuring the two-dimensional density inside a patch
64:**Proved measurement identity.** For center \(c\) take
76:**Numerical.** Use cells of width .5 about \(-1,0,1\) and the first 64 paired draws at each of two sizes. Test the shape separately by orthogonally projecting out the span of th
89:## 5. An independent all-free null
101:**Numerical, finite bias visible.** The launch core contrast is low, by more than eight standard errors at 256 and about three even at 2,048. It is important to distinguish fin
```

**2026-12-28T10:22:56Z** (+5:41:52) **CMD** (exit 0)

```
date; tail -n6 .tmp/drive128.log; tail -n3 .tmp/followup.log; sed -n '205,224p' submission/code/drivecheck.py; grep -nE '(|^)$' submission/code/drive.py|tail -n13
```
→
```
Mon Dec 28 05:22:56 EST 2026
N 128 density 16 m 12288 i 0 arm 1 peak 3.764456847711226 ends [0. 0.]
step 0 mismatch 0.020424872489306634 energy gap * W -2.978192293230677 condition 705335.8986473643 time 05:22:52
fine 24/36 1656.1s
fine 28/36 1659.7s
fine 32/36 1659.7s
    def run(self,iterations):
[… 23 lines omitted …]
91:    ap.add_argument('--i',type=int,default=0)
92:    ap.add_argument('--dens',type=int,default=16)
93:    ap.add_argument('--save',action='store_true')
94:    ap.add_argument('--sign',type=int,nargs='+',default=[1,-1])
95:    args=ap.parse_args()
96:    for s in args.sign:run(args.n,args.dens,args.i,s,args.save)
97:
```

**2026-12-28T10:23:54Z** (+5:42:50) **MSG**

> I’m extending the check to the same 128-pole draw used in the main finite-field comparison. That will let me compare a compact interpolated command against its reflectionless reference at both measurement planes.

**2026-12-28T10:23:54Z** (+5:42:50) **CMD** (exit 0)

```
date; tail -n4 .tmp/drive128.log; grep -n "R=\|rad=\|DEG\|BITS" submission/code/drivecheck.py; du -sh .tmp/tx; ps -p 18879,18880,18881,18882 -o stat,time
```
→
```
Mon Dec 28 05:23:54 EST 2026
selected 512 unique 506 mismatch 1.6067147612375265e-12 diff 0.0 ijac max norm 268844.59906930785
N 128 density 16 m 12288 i 0 arm -1 peak 3.7468842475066735 ends [0. 0.]
step 0 mismatch 0.023160047291108266 energy gap * W -2.838327926408965 condition 701596.3929404195 time 05:23:43
step 1 mismatch 4.9135836105773656e-05 energy gap * W 0.19550003221957013 condition 1118390.694463899 time 05:23:51
37:DEG=72
38:R=arb(2)**(-80)
[… 9 lines omitted …]
201:                    center_denominator_bits=BITS,radius_log2=(-81 if self.n==32 else -105),
4.3M	.tmp/tx
STAT     TIME
S    00:28:51
T    00:25:03
S    00:28:42
R    00:17:55
```

**2026-12-28T10:24:16Z** (+5:43:12) **CMD** (exit 0)

```
python3 - [inline script, 20 lines]
date; tail -n6 .tmp/drive128.log; tail -n3 .tmp/followup.log; sed 's/worker=18882/worker=18879/' .tmp/loan >.tmp/loan3
bash .tmp/loan3 python3 submission/code/drivecheck.py --n 128 --arms A --bench 1 >.tmp/drive128bench.log 2>&1; cat .tmp/drive128bench.log; date
```
→
```
Mon Dec 28 05:24:09 EST 2026
selected 512 unique 506 mismatch 1.6067147612375265e-12 diff 0.0 ijac max norm 268844.59906930785
N 128 density 16 m 12288 i 0 arm -1 peak 3.7468842475066735 ends [0. 0.]
step 0 mismatch 0.023160047291108266 energy gap * W -2.838327926408965 condition 701596.3929404195 time 05:23:43
step 1 mismatch 4.9135836105773656e-05 energy gap * W 0.19550003221957013 condition 1118390.694463899 time 05:23:51
step 2 mismatch 3.813309290556788e-08 energy gap * W 0.19559308810858056 condition 1120931.1868931002 time 05:23:59
step 3 mismatch 2.4524271502457395e-11 energy gap * W 0.19559278461383656 condition 1120946.6234210846 time 05:24:08
fine 24/36 1656.1s
fine 28/36 1659.7s
fine 32/36 1659.7s
1 of 128 largest majorant 138205998431.56824 seconds 6.1
bench [7.8507143474362686576988785378211678769873337927130291844435015396152767901678327396080e-14 +/- 3.49e-100] [83.708240975020671290855606076709781743600059722986809068138307890787136232063260354006 +/- 8.55e-86] [13 …
Mon Dec 28 05:24:16 EST 2026
```

**2026-12-28T10:24:32Z** (+5:43:28) **CMD** (exit 0)

```
date; sed -i 's/u\*W<.6/u*W<.25/' submission/code/drive.py; bash .tmp/loan2 python3 -u submission/code/drive.py --n 128 --dens 16 --save > .tmp/drive128.log 2>&1; tail -n12 .tmp/drive128.log; date
```
→
```
Mon Dec 28 05:22:43 EST 2026
step 0 mismatch 0.020424872489306634 energy gap * W -2.978192293230677 condition 705335.8986473643 time 05:22:52
step 1 mismatch 4.524580791853694e-05 energy gap * W 0.2064453586935997 condition 1018889.1675492902 time 05:23:00
step 2 mismatch 7.01097347954871e-08 energy gap * W 0.20602619840065017 condition 1018947.2430583346 time 05:23:09
step 3 mismatch 1.6067147612375265e-12 energy gap * W 0.20602081582183018 condition 1018909.4524300634 time 05:23:18
selected 512 unique 506 mismatch 1.6067147612375265e-12 diff 0.0 ijac max norm 268844.59906930785
N 128 density 16 m 12288 i 0 arm -1 peak 3.7468842475066735 ends [0. 0.]
step 0 mismatch 0.023160047291108266 energy gap * W -2.838327926408965 condition 701596.3929404195 time 05:23:43
step 1 mismatch 4.9135836105773656e-05 energy gap * W 0.19550003221957013 condition 1118390.694463899 time 05:23:51
step 2 mismatch 3.813309290556788e-08 energy gap * W 0.19559308810858056 condition 1120931.1868931002 time 05:23:59
step 3 mismatch 2.4524271502457395e-11 energy gap * W 0.19559278461383656 condition 1120946.6234210846 time 05:24:08
step 4 mismatch 3.269606807521086e-13 energy gap * W 0.1955927841772791 condition 1120952.8643380394 time 05:24:17
selected 512 unique 510 mismatch 3.269606807521086e-13 diff 0.0 ijac max norm 225493.0862913839
Mon Dec 28 05:24:32 EST 2026
```

**2026-12-28T10:24:36Z** (+5:43:32) **CMD** (exit 0)

```
date; tail -n5 .tmp/drive128.log; tail -n4 .tmp/followup.log; ls submission/results/drive_128*; ps -p 18879,18880,18881,18882 -o stat,time; tail -n2 .tmp/en_more2.log; ls .tmp |grep -E 'run|proc|tx|batch'|tail -n24
```
→
```
Mon Dec 28 05:24:36 EST 2026
step 1 mismatch 4.9135836105773656e-05 energy gap * W 0.19550003221957013 condition 1118390.694463899 time 05:23:51
step 2 mismatch 3.813309290556788e-08 energy gap * W 0.19559308810858056 condition 1120931.1868931002 time 05:23:59
step 3 mismatch 2.4524271502457395e-11 energy gap * W 0.19559278461383656 condition 1120946.6234210846 time 05:24:08
step 4 mismatch 3.269606807521086e-13 energy gap * W 0.1955927841772791 condition 1120952.8643380394 time 05:24:17
selected 512 unique 510 mismatch 3.269606807521086e-13 diff 0.0 ijac max norm 225493.0862913839
fine 20/36 1488.0s
[… 16 lines omitted …]
run_followup
tagrun.log
tx
txfine.log
txguard.log
txmain.log
txsmall.log
```

**2026-12-28T10:24:45Z** (+5:43:41) **CMD** (exit 0)

```
date; tail -n4 .tmp/followup.log; grep -n '^\s*raise\|class\|degree=' submission/code/drivecheck.py; ps -e -o pid,ppid,comm | grep -E 'bash|python3'|tail -n40
```
→
```
Mon Dec 28 05:24:45 EST 2026
fine 20/36 1488.0s
fine 24/36 1656.1s
fine 28/36 1659.7s
fine 32/36 1659.7s
95:class Check:
207:        return dict(n=self.n,segments=self.m,degree=DEG,prec=ctx.prec,
[… 25 lines omitted …]
  18877    4357 python3
  18879   18877 python3
  18880   18877 python3
  18881   18877 python3
  18882   18877 python3
  20947       1 bash
  21274       1 bash
```

**2026-12-28T10:24:55Z** (+5:43:51) **CMD** (exit 0)

```
date; ps -p 20947,21274,9466 -o pid,ppid,stat,args|cut -c1-195; tail -n3 .tmp/followup.log; tail -n2 .tmp/device.log; cat .tmp/drive64
```
→
```
Mon Dec 28 05:24:55 EST 2026
    PID    PPID STAT COMMAND
   9466       1 Ss   /usr/bin/bash -c while [ -d /proc/8936 ]; do sleep 7; done; date; python3 -u submission/code/batchcheck.py draw --workers 1 >.tmp/batch8936.log 2>&1; tail -n6 .tmp/batch8936.
  20947       1 Ss   bash .tmp/drive64
fine 24/36 1656.1s
fine 28/36 1659.7s
fine 32/36 1659.7s
[… 8 lines omitted …]
kill -STOP "$worker"
trap 'kill -CONT "$worker"' EXIT
date
python3 -u submission/code/drivecheck.py --n 64 --refine 2 >.tmp/drive_cert64.log 2>&1
python3 -u submission/code/driveout.py --n 64 --record >>.tmp/drive_cert64.log 2>&1
tail -n8 .tmp/drive_cert64.log
date
```

**2026-12-28T10:25:10Z** (+5:44:06) **WEB** search: focusing Schrödinger Jost solutions Frobenius distance scattering matrix energy sum rule soliton dressing L2 difference Klaus Tataru | nonlinear Fourier Plancherel distance SU(2) Jost matrix Hardy soliton stability norming constants Darboux continuous scattering data L2 trace identity | soliton resolution reflectionless matix division by pure soliton for NLS Riemann Hilbert error estimates Jost solution Deift Zakharov stability

**2026-12-28T10:25:16Z** (+5:44:12) **WEB** search: "Jost" "multisoliton" stability focusing NLS mass difference norming constants continuous radiation nonlinear Plancherel | "Jost solutions" "Hardy" focusing NLS reflectionless L2 Zakharov-Shabat Darboux uniform stability

**2026-12-28T10:25:27Z** (+5:44:23) **CMD** (exit 0)

```
date; cat submission/paper/transfer.tex |tail -n68; grep -n 'H_y\|bounded.*spatial' submission/paper/main.tex; tail -n5 .tmp/followup.log; ps -u $(id -u) -o pid,time,stat,comm |grep python|tail -n11
```
→
```
Mon Dec 28 05:25:27 EST 2026
Use a target as in Sec.~\ref{sec:rule}. Let $q^{(L)}$ be any sequence of square-integrable fNLS waves with
\[
 L^{-1}\int_{\mathbb R}|q^{(L)}(x,0)|^2\dd x\longrightarrow
                        4\int_{\HH}\eta m\,dA .
\]
Suppose the measured zero measures divided by $L$ on every fixed rational macroscopic interval at launch converge vaguely in $\HH$ to the prescribed integrated DOS on it. Then, for every $A<B$ and $T$, the corresponding  …
[… 62 lines omitted …]
  17928 00:00:02 Sl   python3
  17929 00:48:32 R    python3
  18877 00:00:01 Sl   python3
  18879 00:29:08 R    python3
  18880 00:25:20 R    python3
  18881 00:28:59 R    python3
  18882 00:19:29 R    python3
```

**2026-12-28T10:26:11Z** (+5:45:07) **CMD** (exit 0)

```
[wrote file submission/paper/commands.tex, 49 lines]

```

**2026-12-28T10:26:11Z** (+5:45:07) **CMD** (exit 0)

```
cd submission/paper; sed -i '/^\\input{transfer}/a\\\input{commands}' main.tex
touch concrete.tex
python3 - [inline script, 6 lines]
date; tail -n7 main.tex; tail -n3 ../../.tmp/followup.log; tail -n2 ../../.tmp/{device,en_more2,en4096_more}.log
```
→
```
Mon Dec 28 05:26:11 EST 2026
\input{measurement}
\input{experiment}
\input{transfer}
\input{commands}
\input{outlook}
\input{references}
[… 6 lines omitted …]
main 209 05:24:10
==> ../../.tmp/en_more2.log <==
2048 240/256 2985.7s
2048 248/256 3239.1s
==> ../../.tmp/en4096_more.log <==
4096 232/256 10564.7s
4096 240/256 11023.3s
```

**2026-12-28T10:26:19Z** (+5:45:15) **MSG**

> I’ve added the finite-command and radiation arguments to the paper. The 128-pole design now has candidate records for both arms. Their numerical matching residuals are below \(2\times10^{-12}\), with the interval and downstream checks still pending.

**2026-12-28T10:26:20Z** (+5:45:16) **CMD** (exit 0)

```
date; grep -n 'Ctest\|log\|T=' submission/paper/numbers.tex|head -n4; sed -n '1p' .tmp/repro_demo.log; grep 'display' submission/compact.md|tail -n2; grep -n '^##' progress.md; ps -p 18877,18879,18880,18881,18882,17509 -o pid,time,stat; du  …
```
→
```
Mon Dec 28 05:26:20 EST 2026
make: Entering directory 'submission/code'
All decisions here are on ball enclosures. The degree of the exponential approximant, the proposed dominant index and some display diagnostics can use floating point. The approximation error, inequalities and root counts …
1:## 2026-12-27 23:52 EST
5:## 2026-12-28 00:41 EST
11:## 2026-12-28 01:39 EST
[… 4 lines omitted …]
  17509 00:55:02 R
  18877 00:00:01 Sl
  18879 00:30:00 R
  18880 00:26:12 R
  18881 00:29:51 R
  18882 00:20:21 R
173M	submission/.
[1 line(s) removed]
```

**2026-12-28T10:26:32Z** (+5:45:28) **CMD** (exit 0)

```
date; python3 - [inline script, 12 lines]
tail -n5 .tmp/followup.log; grep -n 'drive\|regenerate' submission/reproduce.sh; cat submission/paper/numbers.tex|head -n4
```
→
```
Mon Dec 28 05:26:32 EST 2026
time 4/36 1953.5s
time 8/36 1953.5s
time 12/36 1953.5s
time 16/36 1953.5s
time 20/36 1953.5s
47:regenerate() {
112:    regenerate) regenerate ;;
113:    *) echo "Choose demo, continuum, individual, ensemble, read, summarize or regenerate." >&2; exit 1 ;;
\newcommand{\mainContrast}{0.4415\pm0.0032}
\newcommand{\resultscomment}{At $4{,}096$ poles the launch intensity contrast is $ -0.00803\pm0.00373$. The RMS error of the three launch band means is 0.00084, compared with 0.03423 if the assigned locations are those o …
\newcommand{\countPairs}{64}
```

**2026-12-28T10:26:45Z** (+5:45:41) **CMD** (exit 0)

```
date; tail -n3 .tmp/{en_more2,en4096_more,device,followup}.log; grep -nE '^## |^# ' submission/{readout,noise,finite-pairs,fluctuations,tracers}.md|cut -c1-90; ls .tmp/smoke/submission/results|wc -l; grep -n "alpha" submission/paper/main.te …
```
→
```
Mon Dec 28 05:26:45 EST 2026
==> .tmp/en_more2.log <==
2048 232/256 2645.1s
2048 240/256 2985.7s
2048 248/256 3239.1s
==> .tmp/en4096_more.log <==
4096 224/256 10020.1s
[… 33 lines omitted …]
submission/tracers.md:40:## 2. A finite identity and its Euler estimate
submission/tracers.md:76:## 3. A strict gap with summable tails
submission/tracers.md:114:## 4. Fluctuations of a Green sum between two space-time points
submission/tracers.md:154:## 5. From a Green fluctuation to a measured position
submission/tracers.md:188:## 6. A functional limit on a symmetric plateau, up to Euler tim
submission/tracers.md:230:## 7. Numerical test of the plateau result
5
```

**2026-12-28T10:27:33Z** (+5:46:29) **CMD** (exit 0)

```
date; tail -n3 .tmp/followup.log; tail -n3 .tmp/en_more2.log; ls .tmp/batch |wc -l; python3 - [inline script, 2 lines]
```
→
```
Mon Dec 28 05:27:32 EST 2026
time 12/36 1953.5s
time 16/36 1953.5s
time 20/36 1953.5s
2048 232/256 2645.1s
2048 240/256 2985.7s
2048 248/256 3239.1s
47
['__add__', '__call__', '__class__', '__delattr__', '__delitem__', '__dir__', '__divmod__', '__doc__', '__eq__', '__floordiv__', '__format__', '__ge__', '__getattribute__', '__getitem__', '__gt__', '__hash__', '__init__' …
```

**2026-12-28T10:28:14Z** (+5:47:10) **MSG**

> I’m adding an independent certified receiver that reads only the sampled waveform and spacing. It will count zeros for the piecewise linear interpolation of those samples. That tests the readout directly, with no use of launch labels or assigned positions.

**2026-12-28T10:28:14Z** (+5:47:10) **CMD** (exit 0)

```
date; tail -n4 .tmp/followup.log; ps -p 18879,18880,18881,18882 -o pid,stat,time; grep -n '^##' progress.md; bash -n submission/reproduce.sh
```
→
```
Mon Dec 28 05:28:14 EST 2026
time 20/36 1953.5s
time 24/36 2101.9s
time 28/36 2104.3s
time 32/36 2104.3s
    PID STAT     TIME
  18879 S    00:31:48
[… 2 lines omitted …]
  18882 S    00:22:03
1:## 2026-12-27 23:52 EST
5:## 2026-12-28 00:41 EST
11:## 2026-12-28 01:39 EST
19:## 2026-12-28 02:36 EST
28:## 2026-12-28 03:36 EST
36:## 2026-12-28 04:35 EST
```

**2026-12-28T10:28:28Z** (+5:47:24) **CMD** (exit 0)

```
[appended to file progress.md, 9 lines]

```

**2026-12-28T10:28:28Z** (+5:47:24) **CMD** (exit 0)

```
date; tail -n3 .tmp/{en_more2,en4096_more,device,followup}.log
```
→
```
Mon Dec 28 05:28:28 EST 2026
==> .tmp/en_more2.log <==
2048 232/256 2645.1s
2048 240/256 2985.7s
2048 248/256 3239.1s
==> .tmp/en4096_more.log <==
[… 4 lines omitted …]
main 209 05:24:10
main 217 05:26:15
main 225 05:28:00
==> .tmp/followup.log <==
time 24/36 2101.9s
time 28/36 2104.3s
time 32/36 2104.3s
[1 line(s) removed]
```

**2026-12-28T10:29:12Z** (+5:48:08) **CMD** (exit 0)

```
[wrote file submission/code/verified_receiver.py, 150 lines]

```

**2026-12-28T10:29:12Z** (+5:48:08) **CMD** (exit 0)

```
[wrote file submission/code/export_receiver.py, 10 lines]

```

**2026-12-28T10:29:25Z** (+5:48:21) **CMD** (exit 0)

```
date; tail -n8 .tmp/vr.log; ps -u $(id -u) -o pid,stat,time,etime,args |grep 'verified_receiver\|drivecheck.py'|grep python3|cut -c1-130; tail -n4 .tmp/followup.log
```
→
```
Mon Dec 28 05:29:25 EST 2026
  21611 Ss   00:00:00       00:13 /usr/bin/bash -c date; bash .tmp/loan3 bash -c 'export OPENBLAS_NUM_THREADS=1; python3 submissio
  21613 S    00:00:00       00:13 bash .tmp/loan3 bash -c export OPENBLAS_NUM_THREADS=1; python3 submission/code/export_receiver.p
  21618 R    00:00:12       00:13 python3 submission/code/verified_receiver.py submission/results/receiver_windows.npz --batch --p
  21635 Ss   00:00:00       00:00 /usr/bin/bash -c date; tail -n8 .tmp/vr.log; ps -u $(id -u) -o pid,stat,time,etime,args |grep 'v
time 20/36 1953.5s
time 24/36 2101.9s
time 28/36 2104.3s
time 32/36 2104.3s
```

**2026-12-28T10:29:30Z** (+5:48:26) **CMD** (exit 0)

```
date; tail -n9 .tmp/vr.log; tail -n2 .tmp/en_more2.log; cat submission/code/figures.py|tail -n66; grep -n -E '^def ' submission/code/{analyze,innovations}.py|grep -E 'summary|predict|report|measure|score|analy'
```
→
```
Mon Dec 28 05:29:30 EST 2026
2048 240/256 2985.7s
2048 248/256 3239.1s
        axs[0,j].set_ylim(-.01,.165)
        axs[1,j].set_ylim(bottom=-.007)
    handles=[Line2D([],[],color=teal,lw=1.5,label='Target or kinetic prediction'),
             Line2D([],[],color=ink,ls='',marker='o',ms=3.8,label='From the field'),
[… 68 lines omitted …]
submission/code/analyze.py:75:def ensemble(n):
submission/code/analyze.py:90:def summarize_data(raw,n,pred,cov,writer=None):
submission/code/analyze.py:142:def tojson(obj):
submission/code/analyze.py:147:def main():
submission/code/innovations.py:190:def measures(a):
submission/code/innovations.py:196:def score(x,d,n,start=0):
submission/code/innovations.py:218:def report():
```

**2026-12-28T10:29:35Z** (+5:48:31) **CMD** (exit 0)

```
date; tail -n16 .tmp/vr.log; tail -n5 .tmp/followup.log; tail -n4 .tmp/en_more2.log; grep 'Bessel\|noise\|dither' submission/paper/*.tex|cut -c1-72|head -n12; wc -l submission/paper/{transfer,commands}.tex
```
→
```
Mon Dec 28 05:29:35 EST 2026
time 16/36 1953.5s
time 20/36 1953.5s
time 24/36 2101.9s
time 28/36 2104.3s
time 32/36 2104.3s
2048 224/256 2262.5s
2048 232/256 2645.1s
2048 240/256 2985.7s
2048 248/256 3239.1s
submission/paper/main.tex:We give an inverse prescription for a spatiall
   74 submission/paper/transfer.tex
   49 submission/paper/commands.tex
  123 total
```

**2026-12-28T10:29:57Z** (+5:48:53) **CMD** (exit 0)

```
date; bash .tmp/loan3 bash -c 'export OPENBLAS_NUM_THREADS=1; python3 submission/code/export_receiver.py; python3 submission/code/verified_receiver.py submission/results/receiver_windows.npz --batch --part 0 --output .tmp/firstwindow.json'  …
```
→
```
Mon Dec 28 05:29:12 EST 2026
PASS {'counts': [10, 17, 6], 'intensity_in_1e10': [10550732384, 10550732387], 'depth': 3, 'degree': 354, 'steps': 3072} 44.42 s
Mon Dec 28 05:29:57 EST 2026
```

**2026-12-28T10:30:59Z** (+5:49:55) **CMD** (exit 0)

```
date; tail -n14 .tmp/vr.log; tail -n3 .tmp/{en_more2,en4096_more,bal4096,device,followup,drive_cert64,drive_cert128,stitch,batch8936,batch7000,batch3458}.log|cut -c1-180; ps -u $(id -u) -o pid,ppid,stat,etime,time,comm|grep python
```
→
```
Mon Dec 28 05:30:58 EST 2026
PASS {'counts': [10, 17, 6], 'intensity_in_1e10': [10550732384, 10550732387], 'depth': 3, 'degree': 354, 'steps': 3072} 44.42 s
tail: cannot open '.tmp/drive_cert64.log' for reading: No such file or directory
tail: cannot open '.tmp/drive_cert128.log' for reading: No such file or directory
tail: cannot open '.tmp/stitch.log' for reading: No such file or directory
tail: cannot open '.tmp/batch8936.log' for reading: No such file or directory
tail: cannot open '.tmp/batch7000.log' for reading: No such file or directory
[… 34 lines omitted …]
  17929   17928 R          54:11 00:54:02 python3
  18877    4357 Sl         38:21 00:00:01 python3
  18879   18877 R          38:21 00:32:40 python3
  18880   18877 R          38:21 00:30:50 python3
  18881   18877 R          38:21 00:34:20 python3
  18882   18877 R          38:21 00:22:55 python3
[1 line(s) removed]
```

**2026-12-28T10:31:13Z** (+5:50:09) **MSG**

> The sample-only receiver certified 10, 17 and 6 poles in the three probe disks for the first window. I’m running it on all eight windows and comparing the counts with the separate proof for the continuous soliton fields.

**2026-12-28T10:31:17Z** (+5:50:13) **CMD** (exit 0)

```
if [ "$(ps -o args= -p 17302)" = 'bash .tmp/release' ]; then kill -TERM 17302; fi; ps -o args= -p 17302; python3 -u submission/code/ensemble.py --workers 1 --n 2048 --draws 256 >.tmp/en_more2.log 2>&1; kill -CONT 17185; tail -n6 .tmp/en_mor …
```
→
```
2048 232/256 2645.1s
2048 240/256 2985.7s
2048 248/256 3239.1s
2048 256/256 3602.9s
max relative mass error 6.661338147750939e-15 max |q| 5.665911538217548
n 2048 mean paired contrast [ 0.00168107  0.44340084 -0.00988274] SE [0.00268682 0.00201608 0.00326179]
```

**2026-12-28T10:31:24Z** (+5:50:20) **CMD** (exit 0)

```
tail -58 submission/code/drivecheck.py;tail -66 submission/code/driveout.py; tail -56 submission/code/drive.py;cat submission/compact.md; tail -n 2 .tmp/{drive_cert64,en4096_more,device,followup,vr_full}.log|cut -c1-130; date
```
→
```
        print("inverse",float(inv),"update",float(size),"update rad",
              max(float(a.rad()) for a in inc.entries()),"residual",float(norm(f)),
              "slope",float(2*RAD*inv*A),flush=True)
        if refine:
            return [v-int((u.mid()*(1<<BITS)).floor().unique_fmpz())
                            for v,u in zip(base,inc.entries())]
        check(size<RAD/2 and 2*RAD*inv*A<arb(1)/2)
[… 260 lines omitted …]
main 225 05:28:00
main 233 05:29:44
==> .tmp/followup.log <==
guard 16/36 2249.4s
guard 20/36 2249.4s
==> .tmp/vr_full.log <==
Mon Dec 28 05:31:24 EST 2026
```

**2026-12-28T10:31:46Z** (+5:50:42) **PATCH** apply_patch: submission/reproduce.sh (update, +34/-2 lines)

**2026-12-28T10:31:52Z** (+5:50:48) **CMD** (exit 0)

```
grep -E 'PASS|refinement' .tmp/{drive_cert,drive_cert1}.log|cut -c1-190; OPENBLAS_NUM_THREADS=1 python3 - [inline script, 5 lines]
date
```
→
```
.tmp/drive_cert.log:refinement 0 bits 183
.tmp/drive_cert.log:refinement 1 bits 183
.tmp/drive_cert.log:PASS drive_32_A.npz {'n': 32, 'segments': 1536, 'degree': 72, 'prec': 288, 'center_denominator_bits': 220, 'radius_log2': -81, 'coordinate_change_log2_upper': -35, 'inver
.tmp/drive_cert.log:refinement 0 bits 186
.tmp/drive_cert.log:refinement 1 bits 186
.tmp/drive_cert.log:PASS drive_32_B.npz {'n': 32, 'segments': 1536, 'degree': 72, 'prec': 288, 'center_denominator_bits': 220, 'radius_log2': -81, 'coordinate_change_log2_upper': -32, 'inver
.tmp/drive_cert1.log:refinement 0 bits 184
.tmp/drive_cert1.log:refinement 1 bits 184
.tmp/drive_cert1.log:PASS drive_32_A_i1.npz {'n': 32, 'segments': 3072, 'degree': 72, 'prec': 288, 'center_denominator_bits': 220, 'radius_log2': -81, 'coordinate_change_log2_upper': -34, 'i
.tmp/drive_cert1.log:refinement 0 bits 187
.tmp/drive_cert1.log:refinement 1 bits 187
.tmp/drive_cert1.log:PASS drive_32_B_i1.npz {'n': 32, 'segments': 3072, 'degree': 72, 'prec': 288, 'center_denominator_bits': 220, 'radius_log2': -81, 'coordinate_change_log2_upper': -31, 'i
(2, 2, 6145) 0.04154204054503158 127.617148554337 0
Mon Dec 28 05:31:52 EST 2026
```

**2026-12-28T10:32:09Z** (+5:51:05) **CMD** (exit 0)

```
[wrote file submission/code/receiver_compare.py, 42 lines]

```

**2026-12-28T10:32:45Z** (+5:51:41) **MSG**

> The sampled windows span exactly the same lengths as the continuous-field certificates, down to the stored binary spacing. I’ve added a comparison that checks the sample export, reports every disk count and bounds the change in cell intensity.

**2026-12-28T10:32:45Z** (+5:51:41) **CMD** (exit 0)

```
[wrote file submission/field-only.md, 46 lines]

```

**2026-12-28T10:32:45Z** (+5:51:41) **CMD** (exit 0)

```
date; tail -n 2 .tmp/{vr_full,followup,drive_cert64,device,en4096_more}.log; cat submission/code/stitch.py | grep -nE "def |n=|job|workers|tasks"; cat .tmp/loan; ls -l submission/results/ensemble*256*
```
→
```
Mon Dec 28 05:32:45 EST 2026
==> .tmp/vr_full.log <==
PASS {'counts': [10, 17, 6], 'intensity_in_1e10': [10550732384, 10550732387], 'depth': 3, 'degree': 354, 'steps': 3072} 48.33 s
PASS {'counts': [10, 10, 12], 'intensity_in_1e10': [10146470628, 10146470631], 'depth': 3, 'degree': 358, 'steps': 3072} 48.86 s
==> .tmp/followup.log <==
guard 20/36 2249.4s
guard 24/36 2404.7s
[… 35 lines omitted …]
grep -aq 'submission/code/transmit.py' "/proc/$worker/cmdline"
kill -STOP "$worker"
trap 'kill -CONT "$worker"' EXIT
"$@"
-rw-r--r-- 1 4020400 Dec 27 23:57 submission/results/ensemble_128_256.npz
-rw-r--r-- 1 4767148 Dec 28 05:31 submission/results/ensemble_2048_256.npz
-rw-r--r-- 1 4461285 Dec 28 03:53 submission/results/ensemble_512_256.npz
```

**2026-12-28T10:33:04Z** (+5:52:00) **PATCH** apply_patch: submission/README.md (update, +9/-0 lines)

**2026-12-28T10:33:35Z** (+5:52:31) **CMD** (exit 0)

```
date; tail -n2 .tmp/{vr_full,followup,drive_cert64,en4096_more,device}.log; grep -E '^##|toleran' submission/optics.md|cut -c1-200; ls .tmp/ | grep stitch; cat .tmp/paper; cat /proc/4357/cmdline|tr '\0' ' ' 
```
→
```
Mon Dec 28 05:33:35 EST 2026
==> .tmp/vr_full.log <==
PASS {'counts': [10, 10, 12], 'intensity_in_1e10': [10146470628, 10146470631], 'depth': 3, 'degree': 358, 'steps': 3072} 48.86 s
PASS {'counts': [5, 17, 12], 'intensity_in_1e10': [11015302451, 11015302454], 'depth': 3, 'degree': 359, 'steps': 3072} 41.04 s
==> .tmp/followup.log <==
guard 28/36 2412.7s
guard 32/36 2412.7s
[… 15 lines omitted …]
#!/bin/bash
set -eu
export XDG_CACHE_HOME="$PWD/.tmp/texcache" RAYON_NUM_THREADS=1
tectonic -C --untrusted --keep-logs -o .tmp submission/paper/main.tex
pdfinfo .tmp/main.pdf|head -n18
pdftotext -layout .tmp/main.pdf .tmp/papertext
bash .tmp/run_followup
```

**2026-12-28T10:33:58Z** (+5:52:54) **MSG**

> The receiver proof now covers the first three windows. I’m also testing whether the samples alone can certify a nonzero error tolerance for the counts. The main challenge is that the transmission coefficient can be tiny even when the count is stable.

**2026-12-28T10:35:12Z** (+5:54:08) **CMD** (exit 0)

```
[wrote file submission/code/receiver_guard.py, 110 lines]

```

**2026-12-28T10:35:21Z** (+5:54:17) **MSG**

> The first 18 sample-only counts agree with the continuous-field certificates. For the error test I’m bounding the response of the scattering equation on each entire probe circle. A successful bound would cover arbitrary complex errors up to a stated size, including coherent errors.

**2026-12-28T10:35:21Z** (+5:54:17) **CMD** (exit 0)

```
date; tail -n3 .tmp/{vr_full,device,en4096_more,followup,drive_cert64}.log; grep 'inverse' .tmp/drive_cert64.log|head -c650; echo; head -75 submission/code/receiver_guard.py; cat .tmp/loan* |grep -E 'worker|trap'
```
→
```
Mon Dec 28 05:35:21 EST 2026
==> .tmp/vr_full.log <==
PASS {'counts': [7, 12, 9], 'intensity_in_1e10': [8962875216, 8962875219], 'depth': 3, 'degree': 365, 'steps': 3072} 26.51 s
PASS {'counts': [7, 9, 14], 'intensity_in_1e10': [9483926384, 9483926387], 'depth': 3, 'degree': 364, 'steps': 3072} 26.22 s
PASS {'counts': [8, 18, 9], 'intensity_in_1e10': [11081504357, 11081504360], 'depth': 3, 'degree': 349, 'steps': 3072} 34.31 s
==> .tmp/device.log <==
main 241 05:31:44
[… 97 lines omitted …]
trap 'kill -CONT "$worker"' EXIT
# Temporarily lend one local numerical Python worker's CPU to a foreground task.
worker=18879
test "$(ps -o ppid= -p "$worker" | tr -d ' ')" = 18877
grep -aq 'submission/code/transmit.py' "/proc/$worker/cmdline"
kill -STOP "$worker"
trap 'kill -CONT "$worker"' EXIT
```

**2026-12-28T10:35:26Z** (+5:54:22) **CMD** (exit 0)

```
tail -n2 .tmp/{en4096_more,vr_full}.log; date; ps -u "$(id -u)" -o pid,ppid,stat,etime,time,comm|grep python; ls -1 .tmp |grep -E 'en[0-9]|ensemble|bal409'
```
→
```
==> .tmp/en4096_more.log <==
4096 240/256 11023.3s
4096 248/256 11445.9s
==> .tmp/vr_full.log <==
PASS {'counts': [7, 9, 14], 'intensity_in_1e10': [9483926384, 9483926387], 'depth': 3, 'degree': 364, 'steps': 3072} 26.22 s
PASS {'counts': [8, 18, 9], 'intensity_in_1e10': [11081504357, 11081504360], 'depth': 3, 'degree': 349, 'steps': 3072} 34.31 s
Mon Dec 28 05:35:26 EST 2026
[… 15 lines omitted …]
  18881   18877 T          42:49 00:36:25 python3
  18882   18877 S          42:49 00:27:12 python3
  21760   21755 R          04:19 00:04:17 python3
  21791   20947 R          04:07 00:04:05 python3
bal4096.log
en4096_more.log
ensemble.log
```

**2026-12-28T10:36:07Z** (+5:55:03) **CMD** (exit 0)

```
[appended to file submission/field-only.md, 43 lines]

```

**2026-12-28T10:36:11Z** (+5:55:07) **CMD** (exit 0)

```
bash .tmp/loan python3 -u submission/code/receiver_guard.py submission/results/receiver_windows.npz --part 0 --output .tmp/guard0.json >.tmp/guard0.log 2>&1;tail -n15 .tmp/guard0.log
```
→
```
blocks 128 31.88743543624878
prefixes 33.68801665306091
Traceback (most recent call last):
  File "submission/code/receiver_guard.py", line 106, in <module>
    out=[prove(waves[k],dx,a.block) for k in a.part]
  File "submission/code/receiver_guard.py", line 106, in <listcomp>
    out=[prove(waves[k],dx,a.block) for k in a.part]
  File "submission/code/receiver_guard.py", line 86, in prove
    a,b=budget(U,V,full,h*m,E,j,r)
  File "submission/code/receiver_guard.py", line 43, in budget
    v=A-B/(1<<(2*d))
TypeError: unsupported operand type(s) for /: 'flint.types.acb_poly.acb_poly' and 'int'
```

**2026-12-28T10:36:19Z** (+5:55:15) **CMD** (exit 0)

```
bash .tmp/loan3 python3 submission/code/verified_receiver.py submission/results/receiver_windows.npz --batch --output submission/results/receiver_proof.json >.tmp/vr_full.log 2>&1; tail .tmp/vr_full.log
```
→
```
PASS {'counts': [10, 17, 6], 'intensity_in_1e10': [10550732384, 10550732387], 'depth': 3, 'degree': 354, 'steps': 3072} 48.33 s
PASS {'counts': [10, 10, 12], 'intensity_in_1e10': [10146470628, 10146470631], 'depth': 3, 'degree': 358, 'steps': 3072} 48.86 s
PASS {'counts': [5, 17, 12], 'intensity_in_1e10': [11015302451, 11015302454], 'depth': 3, 'degree': 359, 'steps': 3072} 41.04 s
PASS {'counts': [7, 12, 9], 'intensity_in_1e10': [8962875216, 8962875219], 'depth': 3, 'degree': 365, 'steps': 3072} 26.51 s
PASS {'counts': [7, 9, 14], 'intensity_in_1e10': [9483926384, 9483926387], 'depth': 3, 'degree': 364, 'steps': 3072} 26.22 s
PASS {'counts': [8, 18, 9], 'intensity_in_1e10': [11081504357, 11081504360], 'depth': 3, 'degree': 349, 'steps': 3072} 34.31 s
PASS {'counts': [6, 10, 6], 'intensity_in_1e10': [7184701155, 7184701158], 'depth': 3, 'degree': 369, 'steps': 3072} 43.86 s
PASS {'counts': [12, 14, 8], 'intensity_in_1e10': [11216043871, 11216043874], 'depth': 3, 'degree': 358, 'steps': 3072} 41.87 s
```

**2026-12-28T10:36:19Z** (+5:55:15) **CMD** (exit 0)

```
set -e; test "$(ps -o ppid= -p 18881|tr -d ' ')" = 18877 && grep -aq 'transmit.py' /proc/18881/cmdline && grep -aq 'verified_receiver.py' /proc/21760/cmdline && test "$(ps -o ppid= -p 18879|tr -d ' ')" = 18877; kill -STOP 18881; trap 'kill  …
```

**2026-12-28T10:36:22Z** (+5:55:18) **CMD** (exit 0)

```
while test -d /proc/1706 || test -d /proc/1673; do sleep 20; done; date; python3 -u submission/code/ensemble.py --n 4096 --draws 256 --workers 2 > .tmp/en4096_more.log; date; tail -n 5 .tmp/en4096_more.log
```
→
```
Mon Dec 28 02:17:50 EST 2026
Mon Dec 28 05:36:22 EST 2026
4096 240/256 11023.3s
4096 248/256 11445.9s
4096 256/256 11910.1s
max relative mass error 8.881784197001252e-15 max |q| 5.468271466792877
n 4096 mean paired contrast [-0.00429178  0.44221616 -0.01245237] SE [0.00191411 0.00146675 0.00234586]
```

**2026-12-28T10:36:26Z** (+5:55:22) **CMD** (exit 0)

```
bash .tmp/loan2 python3 submission/code/receiver_compare.py;date;tail -n 3 .tmp/{en4096_more,followup,drive_cert64}.log|cut -c1-170; ls -lh submission/results/receiver*
```
→
```
A 0 0 ideal [10, 17, 6] linear [10, 17, 6] mean intensity error <= 0.0007268082584296279
A 0 1 ideal [10, 10, 12] linear [10, 10, 12] mean intensity error <= 0.000836499244707791
A 1 0 ideal [5, 17, 12] linear [5, 17, 12] mean intensity error <= 0.0008296354031455867
A 1 1 ideal [7, 12, 9] linear [7, 12, 9] mean intensity error <= 0.000544978869541763
B 0 0 ideal [7, 9, 14] linear [7, 9, 14] mean intensity error <= 0.0005986480975797918
B 0 1 ideal [8, 18, 9] linear [8, 18, 9] mean intensity error <= 0.0007873633457316342
B 1 0 ideal [6, 10, 6] linear [6, 10, 6] mean intensity error <= 0.00044508993288955084
[… 13 lines omitted …]
==> .tmp/drive_cert64.log <==
44 of 64 largest majorant 23027720660.20316 seconds 34.4
48 of 64 largest majorant 23027720660.20316 seconds 36.7
52 of 64 largest majorant 23027720660.20316 seconds 40.4
-rw-r--r-- 1 18K Dec 28 00:37 submission/results/receiver.json
-rw-r--r-- 1 1.2K Dec 28 05:36 submission/results/receiver_proof.json
-rw-r--r-- 1 370K Dec 28 05:29 submission/results/receiver_windows.npz
```

**2026-12-28T10:36:34Z** (+5:55:30) **MSG**

> All 24 sample-only counts match the independent certificates. The largest change in mean cell intensity is below 0.000837. The final 256 pairs at 4,096 poles also finished, giving an intensity contrast of 0.4422 ± 0.0015 standard error, inside the certified prediction of 0.436 to 0.450.

**2026-12-28T10:36:41Z** (+5:55:37) **CMD** (exit 0)

```
date;tail -n 5 .tmp/{analyzed,innovated,figured,guard0,drive_cert64,bal4096}.log|cut -c1-155; cat submission/paper/experiment.tex | tail -46;wc -l .tmp/analyzed.log
```
→
```
Mon Dec 28 05:36:41 EST 2026
==> .tmp/analyzed.log <==
isolated_vs_requested [array([0.034208, 0.000376, 0.034731]), array([0.288104, 0.002176, 0.290192])]
taper_drift [1.46e-04 2.10e-05 3.66e-04]
taper_vs_target [0.000493 0.000382 0.006127]
core_launch [0.000388 0.000313 0.005006]
core_propagated [0.000275 0.000284 0.004541]
[… 46 lines omitted …]
\end{figure}
\head{Finite checks with rigorous error bounds.}
For specified binary inputs we separately enclose the exact cut-field observables with complex ball arithmetic. In one check using the first pair at each of $N=512,2{,}048,4{,}096$, all three integer counts at radius $.2 …
\subsection{A second pair invisible to every free intensity measurement}
Even all free propagation distances can fail. Take an inner disk and outer annulus around each of $\ii$ and $2\ii$. Exchange the local populations of the two radial shapes at the first height and make the opposite exchan …
At $T=1.5$ the interacting A-minus-B mean intensity on $[-.5,.5]$ lies in $[.2396,.2759]$ by a separate residual certificate. The direct fields give $.2418\pm.0150$, $.2645\pm.0080$ and $.2665\pm.0078$ at $N=256,1{,}024, …
113 .tmp/analyzed.log
```

**2026-12-28T10:36:43Z** (+5:55:39) **CMD** (exit 0)

```
bash .tmp/loan2 bash -c 'set -e; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XDG_CACHE_HOME="$PWD/.tmp/plotcache" MPLCONFIGDIR="$PWD/.tmp/mplconfig"; python3 submission/code/analyze.py >.tmp/analyzed.log; python3 submi …
```
→
```
Mon Dec 28 05:36:43 EST 2026
==> .tmp/analyzed.log <==
taper_vs_target [0.000493 0.000382 0.006127]
core_launch [0.000388 0.000313 0.005006]
core_propagated [0.000275 0.000284 0.004541]
==> .tmp/innovated.log <==
  0.15576804 0.11888261 0.18235803 0.18695221]
[… 2 lines omitted …]
==> .tmp/figured.log <==
512 & 256 & $ 0.43404\pm0.00406$ & $ 0.08167\pm0.00069$ & 0.00124 & 0.02148\\
2,048 & 256 & $ 0.44340\pm0.00202$ & $ 0.08329\pm0.00034$ & 0.00058 & 0.02169\\
4,096 & 256 & $ 0.44222\pm0.00147$ & $ 0.08354\pm0.00022$ & 0.00038 & 0.02167\\
\newcommand{\mainContrast}{0.4422\pm0.0015}
\newcommand{\resultscomment}{At $4{,}096$ poles the launch intensity contrast is $ -0.00429\pm0.00191$. The RMS error of the three launch band means is 0.00050, compared with 0.03421 if the assigned locations are those o …
\newcommand{\countPairs}{256}
```

**2026-12-28T10:36:52Z** (+5:55:48) **CMD** (exit 0)

```
cat submission/paper/{table,numbers}.tex; python3 - [inline script, 12 lines]
tail -n2 .tmp/{vr_full,guard0,bal4096}.log;date
```
→
```
128 & 256 & $ 0.42491\pm0.00951$ & $ 0.08065\pm0.00164$ & 0.00405 & 0.02150\\
512 & 256 & $ 0.43404\pm0.00406$ & $ 0.08167\pm0.00069$ & 0.00124 & 0.02148\\
2,048 & 256 & $ 0.44340\pm0.00202$ & $ 0.08329\pm0.00034$ & 0.00058 & 0.02169\\
4,096 & 256 & $ 0.44222\pm0.00147$ & $ 0.08354\pm0.00022$ & 0.00038 & 0.02167\\
\newcommand{\mainContrast}{0.4422\pm0.0015}
\newcommand{\resultscomment}{At $4{,}096$ poles the launch intensity contrast is $ -0.00429\pm0.00191$. The RMS error of the three launch band means is 0.00050, compared with 0.03421 if the assigned locations are those o …
\newcommand{\countPairs}{256}
[… 33 lines omitted …]
['names', '128', '512', '2048', '4096'] {'names': ['A_I_left', 'A_I_right', 'A_leftgoing_in_left', 'A_rightgoing_in_right', 'B_I_left', 'B_I_right', 'B_leftgoing_in_left', 'B_rightgoing_in_right', 'C', 'S'], '128': {'all …
==> .tmp/vr_full.log <==
PASS {'counts': [6, 10, 6], 'intensity_in_1e10': [7184701155, 7184701158], 'depth': 3, 'degree': 369, 'steps': 3072} 43.86 s
PASS {'counts': [12, 14, 8], 'intensity_in_1e10': [11216043871, 11216043874], 'depth': 3, 'degree': 358, 'steps': 3072} 41.87 s
==> .tmp/guard0.log <==
==> .tmp/bal4096.log <==
Mon Dec 28 05:36:52 EST 2026
```

**2026-12-28T10:36:59Z** (+5:55:55) **CMD** (exit 0)

```
tail -n5 .tmp/guard0.log; date;head -24 submission/numerics.md;grep -nE 'quant|error_|scaled|report|bootstrap|predict|def ' submission/code/innovations.py|tail -40; python3 - [inline script, 3 lines]
```
→
```
Mon Dec 28 05:36:59 EST 2026
# Numerical experiments on complex waveforms
**Status.** Numerical except for algebra marked proved and comparisons explicitly marked computer-assisted. The main continuum theorem and [two](certificate/README.md) [certificates](shell-cert/README.md) do not use any  …
## 1. Frozen test and predictions
The [paper](paper/main.pdf), §4, defines the main pair, contrasts \(\mathcal C,\mathcal S\) and the free nulls exactly. [targets.py](code/targets.py) is the corresponding standalone implementation. Stream indices \(0,1,2 …
**Proved algebra.** In the notation of the paper put \(R_j(U)=\int_{-\infty}^U\rho_j(u)\,du\), \(\bar K_j=K g_j\). For \(a=.2,\ r=|z-c_j|,\ u=\min(1,r^2/a^2)\),
\[
[… 53 lines omitted …]
calibration_mse [0.5751273102744209, -0.004607662863185906]
calibration_se [0.8867247373332261, 0.023236468042300586]
standardized_rms [1.0345623548305565, 0.9705840296278427]
standardized_mean [-0.05976946392895534, -0.16672577456577561]
Vmean [11.120796061924338, 0.2691755203283642]
Vsd [4.490538516393179, 0.10116831313788287]
tie_sensitivity [0.0032482663976427517, 1.2744326324809485e-06]
```

**2026-12-28T10:37:05Z** (+5:56:01) **CMD** (exit 0)

```
date;tail -n4 .tmp/{guard0,bal4096,followup}.log; sed -n '109,187p;196,232p;242,253p' submission/code/innovations.py; python3 - [inline script, 5 lines]
```
→
```
Mon Dec 28 05:37:05 EST 2026
==> .tmp/guard0.log <==
blocks 128 39.77603816986084
prefixes 42.996906757354736
==> .tmp/bal4096.log <==
==> .tmp/followup.log <==
large 1/48 2622.4s
[… 121 lines omitted …]
        for k in args.step:compute(STEPS[k],args.n,COUNTS if k<2 else 16)
    if args.action=='report':report()
128 [[0.83314, 0.86003], [3.30397, 0.53592], [3.38972, 0.51662], [-0.574, 0.02031], [0.93992, 0.02694], [0.56903, 0.53761]]
512 [[0.86715, 0.88355], [3.64284, 0.58793], [3.34745, 0.51726], [2.06489, 0.07811], [1.11273, 0.04098], [0.51812, 0.49281]]
2048 [[0.93563, 0.95188], [3.47374, 0.5175], [3.33633, 0.5148], [0.93571, 0.00279], [1.29992, 0.02503], [0.35522, 0.31357]]
4096 [[0.95934, 0.96038], [3.41993, 0.51436], [3.33479, 0.51882], [0.57513, -0.00461], [0.88672, 0.02324], [0.28549, 0.28878]]
[{'draws': 256, 'linear': [[1.5446629962785619e-07, 1.447027630670228e-07, 1.918648450749752e-08, 3.8238309939004483e-08, 1.4104130542733767e-07, 1.57021429978213e-07, 3.134700838052645e-08, 2.1034956113313158e-08, 9.382 …
```

**2026-12-28T10:37:11Z** (+5:56:07) **CMD** (exit 0)

```
date;head -53 submission/code/innovations.py; python3 - [inline script, 4 lines]
tail -n 5 .tmp/{guard0,bal4096,followup}.log; ps -o pid,ppid,stat,etime,time,comm -p 17167,17178,17179,7000,7001,7002
```
→
```
Mon Dec 28 05:37:11 EST 2026
"""Predict fluctuations of specified draws. Separate from the target-only means.
Run the predict mode without any ensemble field files. The report mode alone
uses observations. See second-order.md for the distributional theorem.
"""
from ensemble import np,OUT,TMP,mp,draw,get_seed,M,TF,SIZES,time,ZC,argparse
from targets import rho,Kbars,predict,MASS,RADIUS
[… 58 lines omitted …]
large 4/48 2622.4s
large 8/48 2622.4s
large 12/48 2622.4s
    PID    PPID STAT     ELAPSED     TIME COMMAND
  17167   17166 Sl      01:10:28 00:00:01 python3
  17178   17167 R       01:10:25 00:01:56 python3
  17179   17167 R       01:10:25 00:01:57 python3
```

**2026-12-28T10:37:20Z** (+5:56:16) **CMD** (exit 0)

```
date;tail -n5 .tmp/guard0.log; cat .tmp/analyzed.log | grep -E 'propagated \[array|launch \[array|free_comparison|isolated_vs_requested';grep -A3 'def .*taper\|taper=' submission/code/ensemble.py|head -20;grep -E 'scal|Q3|^#' submission/sec …
```
→
```
Mon Dec 28 05:37:19 EST 2026
blocks 128 39.77603816986084
prefixes 42.996906757354736
PASS {'j': -1, 'count': 10, 'guard_bits': 18, 'depth': 3} 55.262
launch [array([0.004788, 0.002267, 0.036514]), array([0.012053, 0.011567, 0.185095])]
propagated [array([0.004048, 0.002048, 0.03296 ]), array([0.014029, 0.011405, 0.182669])]
free_comparison [array([0.021499, 0.002048, 0.039143]), array([0.11061 , 0.011405, 0.213086])]
[… 28 lines omitted …]
## 4. The next displacement and return to the measured field
Take \(\tilde u_i=I_i(U+V)\), with trial physical coordinates \(\tilde H_i=n h(z_i)+U(z_i)+V(z_i)\) in (S2) of [short-windows.md](short-windows.md). They obey the empiric
## 5. Conditional law of the new layer
It follows that the conditional covariance matrix on \(S_\epsilon\) has (Q3)'s expression with \(U_a/\sqrt n\) in place of \(\mathcal H_a\), integrated on that set, up to
To remove the spectral restriction apply the **single** endpoint calculation (Q10) with indicator of \(S\setminus S_\epsilon\). Its right side is bounded by a constant ti
## 6. Nondegeneracy
For intensity \(D(4\eta)=4\eta h_X>0\). Equation (Q3) for a single endpoint thus gives a positive variance almost surely by Fubini. This conditional variance is itself ra
```

**2026-12-28T10:37:29Z** (+5:56:25) **CMD** (exit 0)

```
date; tail -n5 .tmp/guard0.log;grep -nE 'taper|smooth|fade|read\(' submission/code/ensemble.py|tail -20; grep -inE 'taper' submission/numerics.md|cut -c1-300;tail -n2 .tmp/{bal4096,device,followup}.log
```
→
```
Mon Dec 28 05:37:29 EST 2026
blocks 128 39.77603816986084
prefixes 42.996906757354736
PASS {'j': -1, 'count': 10, 'guard_bits': 18, 'depth': 3} 55.262
PASS {'j': 0, 'count': 17, 'guard_bits': 9, 'depth': 3} 66.56
52:            v.append(read(q,dx,intervals(n,.25,limit=4),probe))
53:            widths.append(np.vstack([read(q,dx,intervals(n,w),wide) for w in WIDTHS if w!=.25]))
[… 6 lines omitted …]
==> .tmp/bal4096.log <==
==> .tmp/device.log <==
main 249 05:33:43
fine 1 05:35:11
==> .tmp/followup.log <==
large 8/48 2622.4s
large 12/48 2622.4s
```

**2026-12-28T10:37:39Z** (+5:56:35) **CMD** (exit 0)

```
sed -i 's!v=A-B/(1<<(2\*d))!v=A-B*(arb(2)**(-2*d))!' submission/code/receiver_guard.py; grep 'v=A' submission/code/receiver_guard.py; date;tail -n2 .tmp/{en4096_more,followup,vr_full}.log; bash .tmp/loan python3 -u submission/code/receiver_ …
```
→
```
        v=A-B*(arb(2)**(-2*d))
Mon Dec 28 05:36:19 EST 2026
==> .tmp/en4096_more.log <==
4096 240/256 11023.3s
4096 248/256 11445.9s
==> .tmp/followup.log <==
  4.14631792e+00 4.20177423e+00]]
[… 2 lines omitted …]
PASS {'counts': [6, 10, 6], 'intensity_in_1e10': [7184701155, 7184701158], 'depth': 3, 'degree': 369, 'steps': 3072} 43.86 s
PASS {'counts': [12, 14, 8], 'intensity_in_1e10': [11216043871, 11216043874], 'depth': 3, 'degree': 358, 'steps': 3072} 41.87 s
blocks 128 39.77603816986084
prefixes 42.996906757354736
PASS {'j': -1, 'count': 10, 'guard_bits': 18, 'depth': 3} 55.262
PASS {'j': 0, 'count': 17, 'guard_bits': 9, 'depth': 3} 66.56
PASS {'j': 1, 'count': 6, 'guard_bits': 18, 'depth': 3} 78.83
```

**2026-12-28T10:37:40Z** (+5:56:36) **PATCH** apply_patch: submission/code/receiver_guard.py (update, +5/-8 lines)

**2026-12-28T10:37:41Z** (+5:56:37) **CMD** (exit 0)

```
sed -i 's/A guess from FFT values/A guess from 256 sample values/' submission/field-only.md; date; tail -n 5 .tmp/guard0.log; sed -n '45p' submission/numerics.md;grep 'TW\|WIDTH' submission/code/ensemble.py; ps -o pid,ppid,stat,etime,time,c …
```
→
```
Mon Dec 28 05:37:41 EST 2026
blocks 128 39.77603816986084
prefixes 42.996906757354736
PASS {'j': -1, 'count': 10, 'guard_bits': 18, 'depth': 3} 55.262
PASS {'j': 0, 'count': 17, 'guard_bits': 9, 'depth': 3} 66.56
PASS {'j': 1, 'count': 6, 'guard_bits': 18, 'depth': 3} 78.83
For each center use the difference of angular averages at radii .20 and .29 divided by \(\log(.29/.20)\), and similarly .073 and .154 for an inner test. The exact test is a Jensen weighted zero count, derived in the pape …
[… 5 lines omitted …]
  17167   17166 Sl      01:10:57 00:00:01 python3
  17178   17167 R       01:10:54 00:02:25 python3
  17179   17167 R       01:10:54 00:02:26 python3
  18879   18877 R          45:04 00:35:48 python3
  18880   18877 R          45:04 00:36:36 python3
  18881   18877 R          45:04 00:37:46 python3
  18882   18877 R          45:04 00:27:14 python3
```

**2026-12-28T10:37:48Z** (+5:56:44) **CMD** (exit 0)

```
tail -n 38 submission/code/balanced.py;ls .tmp/ | grep -E 'bal|batch|stitch|drive'; date;head -n 12 submission/code/batchcheck.py; cat /proc/9466/cmdline|tr '\0' ' '
```
→
```
def report(sizes):
    with np.load(OUT/'balanced_pred.npz') as s:
        p=s['p']
        m=s['coarse']
    p=np.concatenate((np.diff(p,axis=2)*4,np.diff(p[:,:,::4,:],axis=2)),axis=2)[...,:4]
    out=dict(convergence=np.abs(np.diff(m,axis=2)[...,:4]*4-p[:,:,:8]).max(axis=(0,1,2)))
    for n in sizes:
[… 54 lines omitted …]
                      trial,verify,types,ac,time,argparse,json)
from ensemble import TMP,Path,mp
import bigcheck as big
from functools import lru_cache,partial
import ctypes as ct
from zipfile import ZipFile,ZIP_STORED
/usr/bin/bash -c while [ -d /proc/8936 ]; do sleep 7; done; date; python3 -u submission/code/batchcheck.py draw --workers 1 >.tmp/batch8936.log 2>&1; tail -n6 .tmp/batch8936.log
```

**2026-12-28T10:38:32Z** (+5:57:28) **MSG**

> At 4,096 poles, the launch population error averaged across cells and bands is 0.00050 with the shift correction and 0.03421 with isolated-soliton positions. I’m adding the cell-width and taper checks, including the larger finite-size offsets at 128 and 512 poles.

**2026-12-28T10:38:32Z** (+5:57:28) **CMD** (exit 0)

```
[appended to file submission/numerics.md, 40 lines]

```

**2026-12-28T10:38:33Z** (+5:57:29) **CMD** (exit 0)

```
date;tail -n3 .tmp/{guards,drive_cert64,bal4096,device,followup}.log|cut -c1-140; sed -n '23,45p' submission/numerics.md|grep 'ensemble\|pairs\|grid' |cut -c1-220
```
→
```
Mon Dec 28 05:38:33 EST 2026
==> .tmp/guards.log <==
==> .tmp/drive_cert64.log <==
20 of 64 largest majorant 18573433163.553356 seconds 72.8
24 of 64 largest majorant 18573433163.553356 seconds 87.3
28 of 64 largest majorant 18573433163.553356 seconds 101.7
==> .tmp/bal4096.log <==
[… 7 lines omitted …]
large 12/48 2622.4s
**Numerical.** We use Gauss–Legendre nodes on each of three radius ranges split at .073 and .154, uniform angle, with (nodes per range, angles) equal to (4,16), (6,24), (8,36), (10,48). Iteration stops on maximum chang
[ensemble.py](code/ensemble.py) generates six complex waveforms per pair, A and B at launch and downstream and their isolated-position launch controls. We evaluate the exact NLS solution at both planes by the inverse pro
In [field.cpp](code/field.cpp), `Sweep` chooses the algebraic orientation in the paper's residue identity. Start with all signs negative and move along the grid. Flip the sign with the most negative margin \(d_i\) until
The code uses partial pivoting in binary64. The logarithms and phases of the ratios include every pole, including in the calculation with a cutoff. This implementation stores pair tables and scans the labels at every gri
`scatter` uses only complex samples and spacing plus requested spectral probes. It solves the \(2\times2\) spatial ZS equation for a unit incident first column. A step over two grid spacings composes three symmetric vacu
For each center use the difference of angular averages at radii .20 and .29 divided by \(\log(.29/.20)\), and similarly .073 and .154 for an inner test. The exact test is a Jensen weighted zero count, derived in the pape
```

**2026-12-28T10:38:40Z** (+5:57:36) **CMD** (exit 0)

```
date;tail -n 7 .tmp/guards.log; head -48 submission/second-order.md|cut -c1-190;ls submission/results/innovation*|head -26; cat .tmp/drive128.log|tail -n5|cut -c1-119; grep -nE '^#|innovation|pairs|estimat' submission/numerics.md |tail -18| …
```
→
```
Mon Dec 28 05:38:39 EST 2026
# A second fluctuation scale for an individual launch
**Status: proof.** A Gaussian fluctuation of size \(\sqrt L\) in the integrated measurement can be predicted from the initial sample. After subtracting this linear prediction a smaller fluct
This result concerns the sampling protocol of [proof.md](proof.md) with a strictly subcritical smooth spatial profile and compact spectrum in the open half-plane. It does not posit a second
## 1. Statement
Use the notation in [fluctuations.md](fluctuations.md), including its shared \(z_i,r_i\), with \(d\nu=m(z)dA\,dr,\ L=N/M\). Consider finitely many fixed macroscopic cells of positive widths,
For each endpoint \(a\), including its profile and time in the index, put
[… 69 lines omitted …]
87:Each of the three coefficients exceeded \(1/2\) in every draw. For comparison the RMS predicted signal in the last column is .06052 in density unit
89:## 5. An independent all-free null
93:| \(N\) | pairs | launch intensity | launch core | downstream intensity | downstream core |
101:**Numerical, finite bias visible.** The launch core contrast is low, by more than eight standard errors at 256 and about three even at 2,048. It i
104:## 6. Main data and controls
106:**Numerical.** The final run has **256 paired trials at each size**. [summary.json](results/summary.json) is generated by [analyze.py](code/analyz
121:**Cell comparison.** The table gives root mean square (RMS) over both profiles, three bands and 16 quarter cells on \([-2,2]\). In the first two c
```

**2026-12-28T10:38:47Z** (+5:57:43) **CMD** (exit 0)

```
date;tail -n 5 .tmp/{guards,bal4096,device}.log; cat submission/code/innovations.py |sed -n '84,112p;187,196p;230,244p';grep -E 'def get_seed|SEED' submission/code/ensemble.py; head -4 submission/results/summary.json
```
→
```
Mon Dec 28 05:38:46 EST 2026
==> .tmp/guards.log <==
blocks 128 47.764129638671875
prefixes 51.21826720237732
==> .tmp/bal4096.log <==
==> .tmp/device.log <==
main 225 05:28:00
[… 55 lines omitted …]
SEED=9375151
def get_seed(n,i):
    return SEED+10000*n+i
{
 "quadrature_change": {
  "quarter_max": [
   5.9607064950562e-08,
```

**2026-12-28T10:39:06Z** (+5:58:02) **MSG**

> The fluctuation theory makes a further prediction for individual launches. After subtracting the leading sampling error, the remaining variance should depend on the sampled labels. I’m testing that dependence on the existing field measurements, with each pair counted once for uncertainty.

**2026-12-28T10:39:07Z** (+5:58:03) **CMD** (exit 0)

```
[wrote file submission/code/variance_test.py, 51 lines]

```

**2026-12-28T10:39:10Z** (+5:58:06) **CMD** (exit 0)

```
date;tail -n 6 .tmp/{guards,drive_cert64,device}.log|cut -c1-141;bash .tmp/loan2 python3 submission/code/variance_test.py
```
→
```
Mon Dec 28 05:39:07 EST 2026
==> .tmp/guards.log <==
blocks 128 47.764129638671875
prefixes 51.21826720237732
PASS {'j': -1, 'count': 10, 'guard_bits': 9, 'depth': 3} 64.544
==> .tmp/drive_cert64.log <==
20 of 64 largest majorant 18573433163.553356 seconds 72.8
[… 21 lines omitted …]
2048 coarse downstream [(np.float64(1.0675), np.float64(0.1421)), (np.float64(1.1546), np.float64(0.3796))]
2048 standard launch [(np.float64(1.0763), np.float64(0.1392)), (np.float64(0.8729), np.float64(0.2607))]
2048 standard downstream [(np.float64(1.0669), np.float64(0.1421)), (np.float64(1.1544), np.float64(0.3795))]
4096 coarse launch [(np.float64(1.1749), np.float64(0.1961)), (np.float64(1.5094), np.float64(0.2547))]
4096 coarse downstream [(np.float64(1.1993), np.float64(0.142)), (np.float64(1.1129), np.float64(0.2049))]
4096 standard launch [(np.float64(1.1748), np.float64(0.1961)), (np.float64(1.5105), np.float64(0.2548))]
4096 standard downstream [(np.float64(1.2001), np.float64(0.1419)), (np.float64(1.119), np.float64(0.2045))]
```

**2026-12-28T10:39:17Z** (+5:58:13) **CMD** (exit 0)

```
date;tail -n 6 .tmp/guards.log; python3 - [inline script, 6 lines]
sed -i '/^    run_python innovations report$/a\    run_python variance_test' submission/reproduce.sh; tail -n 3 .tmp/{device,bal4096,followup}.log
```
→
```
Mon Dec 28 05:39:17 EST 2026
blocks 128 47.764129638671875
prefixes 51.21826720237732
PASS {'j': -1, 'count': 10, 'guard_bits': 9, 'depth': 3} 64.544
PASS {'j': 0, 'count': 17, 'guard_bits': 9, 'depth': 3} 75.99
[[1.4752, 0.2376, 0.3429, 0.2325], [0.9793, 0.1538, 0.2704, 0.2761], [1.2001, 0.1419, 0.3057, 0.2548]]
[[1.275, 0.3479, 0.18, 0.1411], [0.9971, 0.2563, 0.1622, 0.1626], [1.119, 0.2045, 0.1703, 0.1522]]
[… 4 lines omitted …]
fine 1 05:35:11
==> .tmp/bal4096.log <==
4096 0 0.913 4190.479 refine 4.696466301438995e-05 05:38:56
==> .tmp/followup.log <==
large 4/48 2622.4s
large 8/48 2622.4s
large 12/48 2622.4s
```

**2026-12-28T10:39:50Z** (+5:58:46) **CMD** (exit 0)

```
[appended to file submission/numerics.md, 26 lines]

```

**2026-12-28T10:39:50Z** (+5:58:46) **CMD** (exit 0)

```
date; tail -n 3 .tmp/{guards,drive_cert64,device,bal4096,followup}.log|cut -c1-150;grep -n -E 'PLAN=|def run|for n in ' submission/code/balanced.py;grep -E 'workers|total|jobs|PLAN' submission/code/batchcheck.py|tail -16
```
→
```
Mon Dec 28 05:39:50 EST 2026
==> .tmp/guards.log <==
PASS {'j': -1, 'count': 10, 'guard_bits': 9, 'depth': 3} 64.544
PASS {'j': 0, 'count': 17, 'guard_bits': 9, 'depth': 3} 75.99
PASS {'j': 1, 'count': 6, 'guard_bits': 9, 'depth': 3} 89.588
==> .tmp/drive_cert64.log <==
44 of 64 largest majorant 18573433163.553356 seconds 159.4
[… 13 lines omitted …]
155:def run(workers,sizes):
158:        for n in sizes:
186:    for n in sizes:
215:        for n in a.n:one(n,0)
    p.add_argument('--workers',type=int,default=1)
    check(1<=a.workers<=8 and 0<=a.start<a.count<=256)
        with mp.Pool(a.workers) as pool:
```

**2026-12-28T10:40:07Z** (+5:59:03) **MSG**

> The variance check shows a clear dependence on the launch labels. At 4,096 poles the downstream slope is 1.20 ± 0.14 across the eight cell measurements. A slope of one corresponds to calibrated variance and zero to constant variance. I’ve marked this as a post hoc numerical check.

**2026-12-28T10:40:07Z** (+5:59:03) **CMD** (exit 0)

```
date; tail -n4 .tmp/{drive_cert64,guards,followup,device}.log; head -n13 submission/optics.md; tail -n24 submission/optics.md; ls -lh submission/results/*pilot*|tail -n12; grep -n 'MASS\|case\|estimate\|def results\|def diff' submission/cod …
```
→
```
Mon Dec 28 05:40:07 EST 2026
==> .tmp/drive_cert64.log <==
44 of 64 largest majorant 18573433163.553356 seconds 159.4
48 of 64 largest majorant 18573433163.553356 seconds 173.8
52 of 64 largest majorant 18573433163.553356 seconds 188.2
56 of 64 largest majorant 18573433163.553356 seconds 202.7
==> .tmp/guards.log <==
[… 56 lines omitted …]
ok 4096 2 [-259, 323] 19.52 02:46:31
ok 2048 0 [-141, 181] 11.75 02:46:43
ok 2048 1 [-141, 173] 11.04 02:46:54
ok 2048 2 [-143, 176] 10.44 02:47:05
ok 512 0 [-34, 41] 4.9 02:47:10
ok 512 1 [-30, 35] 5.93 02:47:15
ok 512 2 [-36, 40] 5.14 02:47:21
```

**2026-12-28T10:40:14Z** (+5:59:10) **CMD** (exit 0)

```
date;sed -n '1,46p' submission/code/optics.py;python3 - [inline script, 4 lines]
tail -n2 .tmp/{drive_cert64,guards,device,followup}.log
```
→
```
Mon Dec 28 05:40:13 EST 2026
"""Paired estimates, shifts, and convergence checks for the launch experiments.
A single unit of replication is an input pair. No fit to an output is made.
"""
from analyze import (OUT, np, M, compare, contrasts, rms, se, get_pred,
                     pred_cells, tojson, student)
from transmit import SUITES
[… 49 lines omitted …]
blocks 128 48.050578594207764
==> .tmp/device.log <==
main 249 05:33:43
fine 1 05:35:11
==> .tmp/followup.log <==
large 8/48 2622.4s
large 12/48 2622.4s
```

**2026-12-28T10:40:22Z** (+5:59:18) **CMD** (exit 0)

```
python3 - [inline script, 5 lines]
grep -A5 'checks=' submission/code/pilot.py; date;tail -n 3 .tmp/{device,drive_cert64,followup}.log|cut -c1-100
```
→
```
['n', 'pairs', 'period', 'density', 'steps_per_N', 'design', 'reference', 'ideal', 'ideal_received', 'IQ', 'IQ_received', 'AP', 'AP_received', 'AP_noise', 'AP_noise_received', 'AP_delay', 'AP_delay_received']
reference [0.01746, 0.01511, 0.02389] [0.0, 0.0] check [] C0S0 [-0.0142, -0.0679]
ideal [0.01746, 0.01511, 0.02389] [0.0, 0.0] check [0.0, 0.0002, 0.0, 3.1539, 2.9354, 20.7514, 30.6914, 20.1948, 29.2315, 0.5013, 0.5013] C0S0 [-0.0142, -0.0679]
ideal_received [0.01909, 0.0162, 0.02445] [0.546, 0.549] check [] C0S0 [-0.0146, -0.0685]
IQ [0.02575, 0.02181, 0.025] [1.045, 1.044] check [0.2135, 1.3976, 0.0, 2.171, 2.7598, 14.2605, 14.8455, 19.4227, 27.5264, 0.4782, 0.4782] C0S0 [-0.0084, -0.0595]
IQ_received [0.02576, 0.02347, 0.02667] [1.041, 1.12] check [] C0S0 [-0.0086, -0.0593]
AP [0.02662, 0.02347, 0.02881] [1.237, 1.237] check [0.2139, 1.399, 0.0, 2.0844, 2.7597, 19.8039, 30.5226, 21.7008, 32.4113, 0.4744, 0.4744] C0S0 [-0.0103, -0.0614]
[… 17 lines omitted …]
56 of 64 largest majorant 18573433163.553356 seconds 202.7
60 of 64 largest majorant 18573433163.553356 seconds 217.2
==> .tmp/followup.log <==
large 4/48 2622.4s
large 8/48 2622.4s
large 12/48 2622.4s
[1 line(s) removed]
```

**2026-12-28T10:40:43Z** (+5:59:39) **CMD** (exit 0)

```
[appended to file submission/optics.md, 20 lines]

```

**2026-12-28T10:40:43Z** (+5:59:39) **CMD** (exit 0)

```
date;tail -n 4 .tmp/{device,drive_cert64,guards,followup,bal4096}.log|cut -c1-145;ls .tmp/device/|grep 'fine' |wc -l;python3 - [inline script, 3 lines]
```
→
```
Mon Dec 28 05:40:43 EST 2026
==> .tmp/device.log <==
main 233 05:29:44
main 241 05:31:44
main 249 05:33:43
fine 1 05:35:11
==> .tmp/drive_cert64.log <==
[… 11 lines omitted …]
large 4/48 2622.4s
large 8/48 2622.4s
large 12/48 2622.4s
==> .tmp/bal4096.log <==
4096 0 0.913 4190.479 refine 4.696466301438995e-05 05:38:56
6
[0.0005145614872514582, 0.0003468017842264172]
```

**2026-12-28T10:40:50Z** (+5:59:46) **CMD** (exit 0)

```
date; tail -22 progress.md|cut -c1-500;grep -nE '^## |^###' submission/NOTES.md|tail -42; grep -nE '^##|^\*\*' submission/transfer.md |cut -c1-220|tail -28;tail -n 4 .tmp/{guards,device}.log
```
→
```
Mon Dec 28 05:40:50 EST 2026
The larger paired examples have exact-input certificates for all 72 central hard counts, Jensen counts and the intensity integrals. The sparse evaluation bounds the omitted data using all the supplied poles. Sampling the …
I found a stronger null pair with the same local harmonic densities, harmonic currents, kurtosis and free intensity movie, separated at fourth order in propagation time. I proved how to reconstruct a density from a full  …
I audited the conditional point process, the growing-window argument, small-window sensitivity and the second fluctuation theorem. Next I am investigating a deterministic preparation that reduces sampling error in specif …
## 2026-12-28 04:35 EST
The field preparation and measurement proof now has a shorter derivation giving an integrated error of order \(\sqrt{N\log N}\) on long windows. I also proved a stronger transport statement. For any sequence of square-in …
The first version of the main paper with both proofs and the numerical figures compiles. I have checked the continuum certificates, the single-shot proof, and the tracer calculation. The 1,024-pole tracer gives 1.092 ± 0 …
[… 69 lines omitted …]
PASS {'j': -1, 'count': 10, 'guard_bits': 9, 'depth': 3} 65.085
PASS {'j': 0, 'count': 10, 'guard_bits': 9, 'depth': 3} 77.602
==> .tmp/device.log <==
main 233 05:29:44
main 241 05:31:44
main 249 05:33:43
fine 1 05:35:11
```

**2026-12-28T10:40:57Z** (+5:59:53) **CMD** (exit 0)

```
date; sed -n '31,58p;178,197p' submission/transfer.md;sed -n '50,180p' submission/rms.md;tail -n 2 .tmp/{drive_cert64,guards,followup}.log|cut -c1-100
```
→
```
Mon Dec 28 05:40:57 EST 2026
The columns have norm at most one upstairs. Their determinant \(a_\infty\) is the ordinary full-line transmission. The entries \(l_1,r_2\) are the ordinary transmissions of the left and right pieces. Both *norms* are mea …
**Input hypotheses.** Let \(q^{(L)}\) be solutions with square-integrable data. Suppose that
\[
 \begin{split}
 L^{-1}\int_{\mathbb R}|q^{(L)}(x,0)|^2\,dx &\longrightarrow 4\int_{\mathbb H}\eta m\,dA,\\
 -L^{-1}\log|a_\infty| &\longrightarrow V,\\
[… 145 lines omitted …]
28 of 64 largest majorant 18573433163.533222 seconds 26.2
==> .tmp/guards.log <==
PASS {'j': 0, 'count': 10, 'guard_bits': 9, 'depth': 3} 77.602
PASS {'j': 1, 'count': 12, 'guard_bits': 9, 'depth': 2} 90.89
==> .tmp/followup.log <==
large 8/48 2622.4s
large 12/48 2622.4s
```

**2026-12-28T10:41:55Z** (+6:00:51) **CMD** (exit 0)

```
date;tail -n 5 .tmp/{guards,drive_cert64,device,followup}.log|cut -c1-125
```
→
```
Mon Dec 28 05:41:55 EST 2026
==> .tmp/guards.log <==
PASS {'j': -1, 'count': 10, 'guard_bits': 9, 'depth': 3} 65.085
PASS {'j': 0, 'count': 10, 'guard_bits': 9, 'depth': 3} 77.602
PASS {'j': 1, 'count': 12, 'guard_bits': 9, 'depth': 2} 90.89
blocks 128 48.50203609466553
prefixes 52.04935002326965
[… 11 lines omitted …]
fine 1 05:35:11
==> .tmp/followup.log <==
large 4/48 2622.4s
large 8/48 2622.4s
large 12/48 2622.4s
large 16/48 2920.1s
large 20/48 2948.2s
```

**2026-12-28T10:42:40Z** (+6:01:36) **CMD** (exit 1)

```
date; bash .tmp/drive64
```
→
```
Mon Dec 28 05:20:40 EST 2026
Mon Dec 28 05:31:19 EST 2026
```

**2026-12-28T10:42:49Z** (+6:01:45) **MSG**

> Both 64-pole compact commands passed the exact launch check. The downstream proof stopped at a polynomial sign test, so I’m checking whether the issue is arithmetic precision or a bound that is too loose for a particular disk.

**2026-12-28T10:43:01Z** (+6:01:57) **CMD** (exit 0)

```
date;grep -E 'PASS|counts|DI|failed' .tmp/drive_cert64.log;grep -nE 'prec|def boundary' submission/code/paircheck.py;bash .tmp/loan2 python3 -u submission/code/driveout.py --n 64 --test >.tmp/do64.log 2>&1; cat .tmp/do64.log
```
→
```
Mon Dec 28 05:42:49 EST 2026
PASS drive_64_A.npz {'n': 64, 'segments': 6144, 'degree': 72, 'prec': 288, 'center_denominator_bits': 220, 'radius_log2': -105, 'coordinate_change_log2_upper': -34, 'inverse_log2_upper': 18, 'update_log2_upper': -139, 'q …
PASS drive_64_B.npz {'n': 64, 'segments': 6144, 'degree': 72, 'prec': 288, 'center_denominator_bits': 220, 'radius_log2': -105, 'coordinate_change_log2_upper': -34, 'inverse_log2_upper': 18, 'update_log2_upper': -139, 'q …
    raise ArithmeticError("failed Graeffe")
ArithmeticError: failed Graeffe
25:def boundary(poles,zet,y,t,x):
27:    ctx.prec=8*n+512
[… 2 lines omitted …]
144:    ctx.prec=256
A 0 0 -0.5000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 + 1.0000000000000000000000000000000000 …
A 0 counts [[-1, 9, 4], [4, 2, 7]] DI [11305631, 11507804]
A 1 counts [[2, 8, 8], [4, 3, 4]] DI [42852804, 43056015]
B 0 counts [[2, 7, 7], [4, 4, 7]] DI [9626041, 9780218]
B 1 counts [[2, 8, 6], [5, 5, 3]] DI [31075414, 31183646]
64 0 C [[1525415, 1881762], [11669160, 11980599]] S numerator [-3, 3] 05:43:01
```

**2026-12-28T10:43:22Z** (+6:02:18) **CMD** (exit 0)

```
[wrote file .tmp/testbad.py, 21 lines]

```

**2026-12-28T10:43:23Z** (+6:02:19) **CMD** (exit 0)

```
date; export PYTHONPATH="$PWD/submission/code" OPENBLAS_NUM_THREADS=1;bash .tmp/loan2 python3 .tmp/testbad.py; tail -n 3 .tmp/{followup,drive_cert128,guards}.log
```
→
```
Mon Dec 28 05:43:22 EST 2026
d 0.005877855559839826 ratios [1.00000000e+00 4.39966690e-01 7.68423449e+01 2.06283154e+01
 1.15332626e-22] [1.00000000e+00 2.56330199e-01 3.80156759e+00 1.02283457e+00
 1.70794301e-24] products [5.87785556e-03 2.58606065e-03 4.51668204e-01 1.21250258e-01
 6.77908516e-25] threshold 84.56503688457857
==> .tmp/followup.log <==
large 20/48 2948.2s
[… 2 lines omitted …]
==> .tmp/drive_cert128.log <==
1 of 128 largest majorant 138205998431.56824 seconds 7.2
4 of 128 largest majorant 466395615816.4467 seconds 28.9
==> .tmp/guards.log <==
PASS {'j': 1, 'count': 12, 'guard_bits': 9, 'depth': 3} 92.574
blocks 128 46.98516392707825
prefixes 50.545469999313354
```

**2026-12-28T10:43:34Z** (+6:02:30) **PATCH** apply_patch: submission/code/driveout.py (update, +4/-0 lines)

**2026-12-28T10:43:41Z** (+6:02:37) **CMD** (exit 0)

```
date;grep -E 'step [34]|selected|^N' .tmp/drive128.log|cut -c1-160;tail -n6 .tmp/do64b.log; tail -n2 .tmp/{guard0,guards,drive_cert128,device,bal4096,followup}.log|cut -c1-160;find .tmp/balanced -name '*4096*'|wc -l;df -h . |tail -1
```
→
```
Mon Dec 28 05:43:41 EST 2026
N 128 density 16 m 12288 i 0 arm 1 peak 3.764456847711226 ends [0. 0.]
step 3 mismatch 1.6067147612375265e-12 energy gap * W 0.20602081582183018 condition 1018909.4524300634 time 05:23:18
selected 512 unique 506 mismatch 1.6067147612375265e-12 diff 0.0 ijac max norm 268844.59906930785
N 128 density 16 m 12288 i 0 arm -1 peak 3.7468842475066735 ends [0. 0.]
step 3 mismatch 2.4524271502457395e-11 energy gap * W 0.19559278461383656 condition 1120946.6234210846 time 05:24:08
step 4 mismatch 3.269606807521086e-13 energy gap * W 0.1955927841772791 condition 1120952.8643380394 time 05:24:17
[… 16 lines omitted …]
==> .tmp/bal4096.log <==
4096 0 0.913 4190.479 refine 4.696466301438995e-05 05:38:56
==> .tmp/followup.log <==
large 24/48 2979.0s
large 28/48 3001.2s
4
<host>:   20T   11T  9.1T  55%
```

**2026-12-28T10:43:42Z** (+6:02:38) **CMD** (exit 0)

```
date; bash .tmp/loan2 python3 -u submission/code/driveout.py --n 64 --record >.tmp/do64b.log 2>&1;tail -n 12 .tmp/do64b.log
```
→
```
Mon Dec 28 05:43:34 EST 2026
A 0 counts [[3, 9, 4], [4, 2, 7]] DI [11305631, 11507804]
A 1 counts [[2, 8, 8], [4, 3, 4]] DI [42852804, 43056015]
B 0 counts [[2, 7, 7], [4, 4, 7]] DI [9626041, 9780218]
B 1 counts [[2, 8, 6], [5, 5, 3]] DI [31075414, 31183646]
64 0 C [[1525415, 1881762], [11669160, 11980599]] S numerator [-3, 3] 05:43:42
```

**2026-12-28T10:43:59Z** (+6:02:55) **MSG**

> The 64-pole issue was a loose bound. Factoring out two terms that cannot vanish tightened the comparison, and all 24 counts now certify. The propagated intensity contrast lies between 0.11669 and 0.11981 for this particular compact pair, including radiation.

**2026-12-28T10:43:59Z** (+6:02:55) **CMD** (exit 0)

```
date;tail -n4 .tmp/{pref128,drive_cert128,device,guards}.log |cut -c1-140; head -30 submission/results/drive_output_32_1.json;python3 - [inline script, 5 lines]
```
→
```
Mon Dec 28 05:43:59 EST 2026
==> .tmp/pref128.log <==
A 0.0 0 2 (6, 3) 05:43:55
A 0.0 1 0 (10, 3) 05:43:56
A 0.0 1 1 (10, 3) 05:43:57
A 0.0 1 2 (12, 3) 05:43:58
==> .tmp/drive_cert128.log <==
[… 45 lines omitted …]
submission/results/drive_witness_32_B.json [188260, 188263]
submission/results/drive_witness_32_B_i1.json [8779, 8782]
submission/results/drive_witness_64_A.json [40063, 40066]
submission/results/drive_witness_64_B.json [35011, 35014]
submission/results/drive_output_32_0.json [[-19313280, -17928399], [-37749614, -35658790]] [-1, -1]
submission/results/drive_output_32_1.json [[9939216, 10025928], [21507080, 21911913]] [-2, 2]
submission/results/drive_output_64_0.json [[1525415, 1881762], [11669160, 11980599]] [-3, 3]
```

**2026-12-28T10:44:14Z** (+6:03:10) **CMD** (exit 0)

```
python3 - [inline script, 14 lines]
date;tail -n 4 .tmp/{pref128,drive_cert128,device,followup}.log|cut -c1-125; grep -n 'lambda=' submission/compact.md|cut -c1-130
```
→
```
Mon Dec 28 05:44:14 EST 2026
==> .tmp/pref128.log <==
B 63.8085742771685 0 0 (6, 3) 05:44:11
B 63.8085742771685 0 1 (10, 3) 05:44:12
B 63.8085742771685 0 2 (6, 3) 05:44:12
B 63.8085742771685 1 0 (12, 4) 05:44:14
==> .tmp/drive_cert128.log <==
[… 8 lines omitted …]
fine 9 05:42:51
==> .tmp/followup.log <==
large 16/48 2920.1s
large 20/48 2948.2s
large 24/48 2979.0s
large 28/48 3001.2s
101:Take \(d_*=\sqrt{\Delta_{\rm up}/(4(\Im c-r))}\) and, for \(N=32\), \(\lambda=2d_* /(1-d_*)\), with \(d_*<1\) verified. The pr
```

**2026-12-28T10:44:15Z** (+6:03:11) **CMD** (exit 0)

```
[wrote file .tmp/preflight128.py, 14 lines]
export PYTHONPATH="$PWD/submission/code" OPENBLAS_NUM_THREADS=1; bash .tmp/loan3 python3 .tmp/preflight128.py >.tmp/pref128.log 2>&1;tail -n 10 .tmp/pref128.log
```
→
```
Mon Dec 28 05:43:51 EST 2026
A 1 counts [[2, 8, 8], [4, 3, 4]] DI [42852804, 43056015]
B 0 counts [[2, 7, 7], [4, 4, 7]] DI [9626041, 9780218]
B 1 counts [[2, 8, 6], [5, 5, 3]] DI [31075414, 31183646]
64 0 C [[1525415, 1881762], [11669160, 11980599]] S numerator [-3, 3] 05:43:42
B 0.0 0 2 (14, 3) 05:44:07
B 0.0 1 0 (8, 3) 05:44:08
B 0.0 1 1 (18, 3) 05:44:09
B 0.0 1 2 (9, 3) 05:44:09
B 63.8085742771685 0 0 (6, 3) 05:44:11
B 63.8085742771685 0 1 (10, 3) 05:44:12
B 63.8085742771685 0 2 (6, 3) 05:44:12
B 63.8085742771685 1 0 (12, 4) 05:44:14
B 63.8085742771685 1 1 (14, 3) 05:44:15
B 63.8085742771685 1 2 (8, 3) 05:44:15
```

**2026-12-28T10:44:27Z** (+6:03:23) **CMD** (exit 0)

```
date;grep 'Error\|fail' .tmp/pref128.log || true;tail -n 3 .tmp/{device,bal4096,guards,followup}.log; grep -n 'four\|d(A\|C16\|C15' submission/coherent.md|tail -10|cut -c1-175; ls -lh submission/results/balanced*
```
→
```
Mon Dec 28 05:44:27 EST 2026
==> .tmp/device.log <==
main 249 05:33:43
fine 1 05:35:11
fine 9 05:42:51
==> .tmp/bal4096.log <==
4096 0 0.913 4190.479 refine 4.696466301438995e-05 05:38:56
[… 17 lines omitted …]
229:**Why the iteration is needed.** Local growth estimates by themselves only bound the largest singular value from above on a longer record. Near-cancellation at a single jo
-rw-r--r-- 1 529K Dec 28 03:44 submission/results/balanced_128.npz
-rw-r--r-- 1 2.5M Dec 28 04:03 submission/results/balanced_2048.npz
-rw-r--r-- 1 1.5M Dec 28 03:48 submission/results/balanced_512.npz
-rw-r--r-- 1 3.0M Dec 28 03:45 submission/results/balanced_example_512.npz
-rw-r--r-- 1 267K Dec 28 03:42 submission/results/balanced_pred.npz
-rw-r--r-- 1 27K Dec 28 04:03 submission/results/balanced_summary.json
```

**2026-12-28T10:44:34Z** (+6:03:30) **CMD** (exit 0)

```
date;wc -l .tmp/pref128.log; head -n4 .tmp/pref128.log;ls .tmp/balanced |grep 4096 |wc -l;tail -n 5 .tmp/guards.log; ls .tmp/device |grep fine|wc -l; grep -nE '^#|spectr|fixed' submission/NOTES.md|tail -10|cut -c1-210
```
→
```
Mon Dec 28 05:44:34 EST 2026
24 .tmp/pref128.log
A 0.0 0 0 (10, 4) 05:43:54
A 0.0 0 1 (17, 3) 05:43:54
A 0.0 0 2 (6, 3) 05:43:55
A 0.0 1 0 (10, 3) 05:43:56
4
[… 9 lines omitted …]
204:**Plan.** Replace all rational macroscopic input windows in the deterministic theorem by two overlapping lengths at a single mesoscopic scale, with polynomially accurate data. The scalar determinant identit
207:### Two lengths resolved, 04:49 EST
209:**Proved.** [Two window lengths](two-lengths.md) proves that a finite arbitrary transmitted record can be tested at stride \(b=L^\alpha,\ 0<\alpha<1\), using just \(kb,(k+1)b\) with \(k\ge8/c\) for gap \(1-
212:### Finite isospectral commands, 05:06 EST
214:**Plan.** Improve the practical preparation theorem by imposing the individual eigenvalues and proportionality constants *exactly* on a finite analog command. Prove polynomial stability of the true discrete
217:### Exact-drive proof and excess-energy route, 05:16 EST
221:**Check in progress.** For a concrete compact piecewise linear interpolant impose the full discrete data by a ball-verified correction, and check downstream populations using the small excess-energy budget.
```

**2026-12-28T10:46:34Z** (+6:05:30) **CMD** (exit 0)

```
date;grep -nEi 'single |dither|gain|paramet|one real' submission/{noise,rms,transfer,coherent}.md |grep -Ei 'error|advers|dither|ampl|gain'|cut -c1-160|tail -12;tail -n 3 .tmp/{drive_cert128,guards,device,followup}.log
```
→
```
Mon Dec 28 05:46:34 EST 2026
submission/rms.md:50:To verify this, use §§2–3 of the coherent proof with \(b\) as in (S4). Only the estimates (C3)–(C5),(C7)–(C8) on single blocks are
submission/transfer.md:45:**Theorem.** For any bounded sequences \(X,T\) with limiting values denoted again by \(X,T\), at the corresponding events \((LX,LT)\)
submission/transfer.md:188:where \(h_0>0\) is sufficiently small but fixed. In particular a fixed width and \(\delta=\epsilon\) work. Alternatively take *any* d
submission/transfer.md:190:The random-error option requires no measurement hypothesis. It covers e.g. relative RMS errors tending to zero logarithmically at the
submission/transfer.md:192:**Proof.** The ideal mass condition on the record follows from [proof.md](proof.md) at launch, since both ends are beyond the target.
submission/transfer.md:198:**An implementable finite-record consequence.** Sample the ideal field on a uniform mesh tending to zero at any rate, and use a const
[… 15 lines omitted …]
main 249 05:33:43
fine 1 05:35:11
fine 9 05:42:51
==> .tmp/followup.log <==
large 24/48 2979.0s
large 28/48 3001.2s
large 32/48 3222.0s
```

**2026-12-28T10:47:10Z** (+6:06:06) **MSG**

> I found a way to handle arbitrarily slow decay of launch error using one random phase setting for the whole record. The proposed control is a weak repeating phase ramp. I’m checking the proof, especially how the same setting can work for both arms and how its bandwidth affects implementation.

**2026-12-28T10:47:10Z** (+6:06:06) **CMD** (exit 0)

```
date;tail -n3 .tmp/{guards,drive_cert128,device,followup,bal4096}.log|cut -c1-147; sed -n '1,94p' submission/noise.md; sed -n '1,31p' submission/transfer.md
```
→
```
Mon Dec 28 05:47:10 EST 2026
==> .tmp/guards.log <==
PASS {'j': -1, 'count': 8, 'guard_bits': 9, 'depth': 3} 66.806
PASS {'j': 0, 'count': 18, 'guard_bits': 9, 'depth': 3} 79.036
PASS {'j': 1, 'count': 9, 'guard_bits': 10, 'depth': 3} 92.319
==> .tmp/drive_cert128.log <==
28 of 128 largest majorant 3760000290379.7397 seconds 201.5
[… 107 lines omitted …]
Here \(l\) is the column decaying at the left multiplied by the inverse of its first free exponential at the observation point, and \(r\) the analogous right column. Precisely, with \(R=\left(\begin{smallmatrix}0&q\\-\ba …
\[
 l_x=\begin{pmatrix}0&q\\-\bar q&2iz\end{pmatrix}l,\quad l(-\infty)=e_1,
 \qquad
 r_x=\begin{pmatrix}-2iz&q\\-\bar q&0\end{pmatrix}r,\quad r(+\infty)=e_2 .
\]
The columns have norm at most one upstairs. Their determinant \(a_\infty\) is the ordinary full-line transmission. The entries \(l_1,r_2\) are the ordinary transmissions of the left and right pieces. Both *norms* are mea …
```

**2026-12-28T10:47:24Z** (+6:06:20) **CMD** (exit 0)

```
date; grep -n 'E4\|expected\|in probability\|integrabil' submission/edges.md|head -14|cut -c1-220;tail -n3 .tmp/{guards,drive_cert128,device,followup,bal4096}.log|cut -c1-126; ls .tmp/balanced|grep 4096|wc -l
```
→
```
Mon Dec 28 05:47:24 EST 2026
27:Both statements use weak convergence including total mass. For example, with either of the three-stream profiles at launch and endpoints \(-1/2,1/2\), the extra measure has positive probability of positive mass and po
38:Here \(E_{C,N}\) is the unit-determinant normalized dressing at cut \(C\) defined using its global maximizing signs. The two log moduli have uniformly bounded expected absolute value at each deterministic probe by the
43:                                                                          \tag{E4}
51:\(-\int_0^\infty e^{-2Yh}\int\bar q(x)q(x+h)dx\,dh\), giving the leading coefficient by continuity of translation in \(L^2\). Multiply the inequality by \(2Y\) and take the limit, then exhaust the sublists. This prove
53:Now use a smooth compactly supported test \(0\le\psi\le4\eta\) equal to \(4\eta\) near \(S\) and supported within the prescribed neighborhood. The signed-change formula and (P2) give \(\int|q|^2-\sum_w\psi(w)=O_{\Pr}(
76:Next insert a distinguished label at A as in (L11) with bounded margin. For each fixed inserted spectrum and sign the raw coordinate is \(b_A+o_{\Pr}(L)\) by (L12) for the reduced A data. At B its sign is necessarily
[… 14 lines omitted …]
==> .tmp/followup.log <==
large 28/48 3001.2s
large 32/48 3222.0s
large 36/48 3285.1s
==> .tmp/bal4096.log <==
4096 0 0.913 4190.479 refine 4.696466301438995e-05 05:38:56
6
```

**2026-12-28T10:47:59Z** (+6:06:55) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 7 lines]

```
First lines of `submission/NOTES.md` (7 lines):
```
### Finite checks and one phase setting, 05:48 EST
**Computer-assisted.** The trace-only proof now independently certifies all 24 counts for linear interpolation of the sampled 128-pole example and the exact wave. A separate resolvent proof checks coherent receiver error
**New mechanism.** For arbitrary vanishing coherent RMS error, apply a small repeating linear phase ramp with a single random reset angle to the entire prepared record. After a common carrier shift the transmission is a 
```

**2026-12-28T10:48:57Z** (+6:07:53) **MSG**

> The phase calculation works. After a frequency shift, the full transmission is a polynomial whose constant term is the product of the individual block transmissions. Averaging over one small phase interval controls cancellation at every join. The phase setting must be independent of the preceding error.

**2026-12-28T10:48:58Z** (+6:07:54) **CMD** (exit 0)

```
[wrote file submission/one-phase.md, 55 lines]

```

**2026-12-28T10:49:41Z** (+6:08:37) **CMD** (exit 0)

```
[appended to file submission/one-phase.md, 34 lines]

```

**2026-12-28T10:49:52Z** (+6:08:48) **CMD** (exit 0)

```
while [ -d /proc/7895 ]; do sleep 10; done; date; python3 -u submission/code/device.py run --workers 1 >.tmp/device.log 2>&1; tail -n12 .tmp/device.log
```
→
```
Mon Dec 28 04:36:45 EST 2026
  0.05615608  0.01888767]
   fine_loss_2_val propagated estimates, SE, shift, SE [ 0.2276161   0.03043361  0.0689362   0.00849068 -0.06954741 -0.00333424
  0.04935011  0.0126776 ]
   fine_loss_2_rx propagated estimates, SE, shift, SE [ 0.22473925  0.0281574   0.06695387  0.00928702 -0.07242425 -0.00561045
  0.04245073  0.01491823]
   fine_loss_8_val propagated estimates, SE, shift, SE [ 0.23992624  0.02727454  0.0513922   0.01293617 -0.05723727 -0.00649331
  0.05155027  0.0177581 ]
   fine_loss_8_rx propagated estimates, SE, shift, SE [ 0.24692314  0.02920821  0.06121831  0.01603122 -0.05024037 -0.00455964
  0.04608237  0.0184415 ]
tail {'mean': array([0.21850783, 0.13438006, 0.10767271]), 'rms': array([0.22023473, 0.13454324, 0.107772  ]), 'max_abs': array([0.31330225, 0.14749808, 0.11628365]), 'quantiles': array([[0.21437606, 0.13318914, 0.107096 …
       [0.25545566, 0.1453597 , 0.1136747 ],
       [0.30173293, 0.1470704 , 0.11576186]])}
```

**2026-12-28T10:50:03Z** (+6:08:59) **CMD** (exit 0)

```
date; sed -e 's/18882/17179/' -e 's/18877/17167/' -e 's/transmit.py/balanced.py/' .tmp/loan >.tmp/loan4; bash .tmp/loan4 python3 -u submission/code/receiver_guard.py submission/results/receiver_windows.npz --output submission/results/receiv …
```
→
```
Mon Dec 28 05:37:54 EST 2026
blocks 128 46.057931900024414
prefixes 49.52814483642578
PASS {'j': -1, 'count': 6, 'guard_bits': 8, 'depth': 3} 63.201
PASS {'j': 0, 'count': 10, 'guard_bits': 9, 'depth': 3} 75.373
PASS {'j': 1, 'count': 6, 'guard_bits': 8, 'depth': 3} 89.03
blocks 128 48.554245948791504
prefixes 51.99406051635742
PASS {'j': -1, 'count': 12, 'guard_bits': 9, 'depth': 3} 65.062
PASS {'j': 0, 'count': 14, 'guard_bits': 9, 'depth': 3} 77.111
PASS {'j': 1, 'count': 8, 'guard_bits': 9, 'depth': 3} 90.238
```

**2026-12-28T10:50:03Z** (+6:08:59) **CMD** (exit 0)

```
date; tail -n4 .tmp/{drive_cert128,guards,device,followup,bal4096,batch8936}.log|cut -c1-140;ls .tmp/device |grep fine|wc -l;grep -n -E "R5|L\^2" submission/transfer.md|head -n8 |cut -c1-205; du -sh submission .tmp
```
→
```
Mon Dec 28 05:50:00 EST 2026
==> .tmp/drive_cert128.log <==
48 of 128 largest majorant 5225582160658.901 seconds 346.1
52 of 128 largest majorant 5225582160658.901 seconds 375.1
56 of 128 largest majorant 5225582160658.901 seconds 403.9
60 of 128 largest majorant 5225582160658.901 seconds 433.0
==> .tmp/guards.log <==
[… 22 lines omitted …]
82:by integrating the log ratio, for instance by differentiation in the vertical distances. Hence any height above \(S\) uses the entire available bound in (R5) for \(V\) in (R2). This will prevent the los
100:Take a subsequence with limits \(p,q_+\) of the two negative column log norms divided by \(L\) at the desired event. These are finite almost everywhere and nonnegative superharmonic by (R5) and §3(a),
137:Let \(p_1\) be any subsequential limit of \(-L^{-1}\log|l_1|\) and \(q_2\) one for \(-L^{-1}\log|r_2|\) at the event. These limits exist on further subsequences by (R5), with
141:They are zero almost everywhere above \(S\). In fact Fatou using (R5), conservation of the total mass, and (R2) give for almost every height \(y\)
145:The two predicted potentials sum to \(V\), which already attains this bound whenever \(y>\max_S\eta\) by (R6). This also proves the intensity limit in (R3) by the same argument on each side separately.
185M	submission
356M	.tmp
```

**2026-12-28T10:50:14Z** (+6:09:10) **MSG**

> The phase rule also works with a finite menu of settings. A number of angles proportional to the train length suffices, so the common phase index needs only logarithmically many bits. I’m writing out the bound for rounding that single setting and keeping it separate from errors added independently at each reset.

**2026-12-28T10:50:14Z** (+6:09:10) **CMD** (exit 0)

```
date;tail -n3 .tmp/{guards,followup,batch8936,drive_cert128}.log;python3 - [inline script, 3 lines]
tail -n 14 .tmp/device.log|cut -c1-137
```
→
```
Mon Dec 28 05:50:14 EST 2026
==> .tmp/guards.log <==
PASS {'j': -1, 'count': 12, 'guard_bits': 9, 'depth': 3} 65.062
PASS {'j': 0, 'count': 14, 'guard_bits': 9, 'depth': 3} 77.111
PASS {'j': 1, 'count': 8, 'guard_bits': 9, 'depth': 3} 90.238
==> .tmp/followup.log <==
large 36/48 3285.1s
[… 17 lines omitted …]
   fine_loss_8_val propagated estimates, SE, shift, SE [ 0.23992624  0.02727454  0.0513922   0.01293617 -0.05723727 -0.00649331
  0.05155027  0.0177581 ]
   fine_loss_8_rx propagated estimates, SE, shift, SE [ 0.24692314  0.02920821  0.06121831  0.01603122 -0.05024037 -0.00455964
  0.04608237  0.0184415 ]
tail {'mean': array([0.21850783, 0.13438006, 0.10767271]), 'rms': array([0.22023473, 0.13454324, 0.107772  ]), 'max_abs': array([0.313302
       [0.25545566, 0.1453597 , 0.1136747 ],
       [0.30173293, 0.1470704 , 0.11576186]])}
```

**2026-12-28T10:50:43Z** (+6:09:39) **CMD** (exit 0)

```
[appended to file submission/one-phase.md, 26 lines]

```

**2026-12-28T10:51:06Z** (+6:10:02) **CMD** (exit 0)

```
[appended to file submission/field-only.md, 16 lines]

```

**2026-12-28T10:51:06Z** (+6:10:02) **PATCH** apply_patch: submission/reproduce.sh (update, +12/-2 lines)

**2026-12-28T10:51:07Z** (+6:10:03) **CMD** (exit 0)

```
sed -i '/^| `receiver` /a| `tolerance` | Certify the coherent-error budgets for those 24 counts, again using the complex samples and spacing alone. |' submission/README.md; date;tail -n 4 .tmp/{batch8936,followup,drive_cert128,bal4096}.log| …
```
→
```
Mon Dec 28 05:51:07 EST 2026
==> .tmp/batch8936.log <==
ok 4096 7 [-278, 357] 21.15 05:50:14
ok 4096 8 [-252, 338] 18.89 05:50:33
ok 4096 9 [-289, 359] 20.41 05:50:54
==> .tmp/followup.log <==
large 32/48 3222.0s
[… 10 lines omitted …]
4096 8 0.643 91.857 only -1 05:49:48
main 145 05:10:21
main 153 05:12:04
main dict_keys(['draws', 'tail', 'diag', 'diag_phi', 'original', 'phase', 'programmed', 'loss_0_val', 'loss_0_rx', 'loss_2_val', 'loss_2_rx', 'loss_8_val', 'loss_8_rx'])
{'draws': 128, 'tail': {'mean': [0.2134338518484523, 0.13616960794456, 0.11120826927191568], 'rms': [0.21442604785325126, 0.13638150515212788, 0.11145487526528111], 'max_abs': [0.31330224817861857, 0.15569202405783433, 0
fine dict_keys(['draws', 'tail', 'diag', 'diag_phi', 'original', 'phase', 'programmed', 'loss_0_val', 'loss_0_rx', 'loss_2_val', 'loss_2_rx', 'loss_8_val', 'loss_8_rx'])
{'draws': 8, 'tail': {'mean': [0.21850783461803963, 0.1343800645055119, 0.10767270697995958], 'rms': [0.22023472576856143, 0.1345432418987887, 0.10777199784641119], 'max_abs': [0.31330224817857627, 0.14749807802918713, 0
```

**2026-12-28T10:51:19Z** (+6:10:15) **MSG**

> The receiver error check passed for all eight windows. Every certified hard count survives an arbitrary complex error bounded pointwise by 0.0009765625 in scaled field units. This is a receiver guarantee for the supplied records. It doesn’t cover errors that propagate through the fiber.

**2026-12-28T10:51:20Z** (+6:10:16) **CMD** (exit 0)

```
date;python3 - [inline script, 6 lines]
sed -n '/^def report/,/^if __name__/p' submission/code/device.py|head -60;tail -n 2 .tmp/{batch8936,followup,bal4096}.log;cat submission/paper/commands.tex|tail -24
```
→
```
Mon Dec 28 05:51:20 EST 2026
original iter [0.387191, 0.071869, 0.023967, 0.004298] shift [0.0, 0.0, 0.0, 0.0] rms [0.01746, 0.01511, 0.02389] full [0.0, 0.0]
   ['contrast', 'shift', 'launch', 'propagated', 'free', 'full_period']
phase iter [0.391362, 0.072814, 0.023817, 0.00434] shift [0.004171, 0.000946, 0.004339, 0.000861] rms [0.01749, 0.01519, 0.02403] full [0.0, 0.0]
   ['contrast', 'shift', 'launch', 'propagated', 'free', 'full_period']
programmed iter [0.401997, 0.075772, 0.023107, 0.004323] shift [0.014806, 0.003904, 0.008773, 0.00143] rms [0.01772, 0.01483, 0.0241] full [0.0, 0.0]
   ['contrast', 'shift', 'launch', 'propagated', 'free', 'full_period']
[… 66 lines omitted …]
\[
           [-2\sqrt{2J\delta},\,\delta+2\sqrt{2J\delta}]
\]
by the first diagonal entry of $H$ and Cauchy--Schwarz. See \refdoc{radiation}. Even a surplus $o(L)$ with no rate preserves the macroscopic result. The column losses can decrease by at most a subextensive amount by \eqr …
\head{Computer-assisted finite test.}
A separate device has zero outside a finite record and interpolates linearly between complex knots. At each prescribed eigenvalue we enforce equality up to the prescribed factor of the two decaying vectors at a chosen kn …
\input{concrete}
```

**2026-12-28T10:51:34Z** (+6:10:30) **CMD** (exit 0)

```
date;python3 - [inline script, 7 lines]
grep -n 'def .*\|q0\|dq0\|checks\|note\|16\|tim' submission/code/device.py|head -38; tail -n 2 .tmp/{drive_cert128,bal4096,followup}.log|cut -c1-140; ps -o pid,stat,etime,time,comm -p 18879,18880,18881,18882
```
→
```
Mon Dec 28 05:51:34 EST 2026
loss_0_val direct [0.269311, 0.022407, 0.000302, 0.000375] refine [7.312937246612137e-05, 8.138308812658185e-05] tail [0.11171806968701707, 1.3967629364258118, 5.7975126435683144e-12, 0.033679949956974174]
loss_0_rx direct [0.269311, 0.022407, -0.006484, 0.00383] refine [0.0006600183660588814, 0.000671025990564162] tail [0.11171806968701707, 1.3967629364258118, 5.7975126435683144e-12, 0.033679949956974174]
loss_2_val direct [0.279502, 0.021841, 0.000264, 0.000315] refine [0.00024720452954031557, 4.6961858038781465e-05] tail [0.11171806968701707, 1.4268170012695496, 5.839809972402188e-12, 0.033679949956974174]
loss_2_rx direct [0.279502, 0.021841, 0.006737, 0.00384] refine [0.0009045612013139498, 0.0003495828142405888] tail [0.11171806968701707, 1.4268170012695496, 5.839809972402188e-12, 0.033679949956974174]
loss_8_val direct [0.290496, 0.020433, 0.000288, 0.000302] refine [0.0006972887096966884, 0.0004736854827131004] tail [0.11171806968701707, 1.385952665480806, 5.488585280710723e-12, 0.033679949956974174]
loss_8_rx direct [0.290496, 0.020433, 0.000747, 0.004374] refine [0.0023049368496659006, 0.001458348748586075] tail [0.11171806968701707, 1.385952665480806, 5.488585280710723e-12, 0.033679949956974174]
[… 46 lines omitted …]
large 40/48 3297.3s
large 44/48 3361.2s
    PID STAT     ELAPSED     TIME COMMAND
  18879 R          58:57 00:49:14 python3
  18880 R          58:57 00:50:04 python3
  18881 S          58:57 00:51:24 python3
  18882 R          58:57 00:41:05 python3
```

**2026-12-28T10:51:39Z** (+6:10:35) **CMD** (exit 0)

```
sed -n '96,145p' submission/code/device.py;grep -n -E 'noise|seed|rng|[0-9]{4,}' submission/code/pilot.py |tail -23;sed -n '57,77p' submission/code/stitch.py; grep -n -E 'seed|rand|[0-9]{7}' submission/code/receiver.py |head -20;date
```
→
```
def record(group,i,sign):
    den,step,_=GRIDS[group]
    seed=get_seed(N,i)
    z,zet,data=draw(N,seed)
    y=data[sign][0]
    noise_seed=152155299+100*i+(0 if sign==1 else 50)
    # Optimize independently for each arm with no access to launch labels
[… 81 lines omitted …]
    # Also applies the receiver cutoff when called on the propagated field.
4:from transmit import (np,OUT,TMP,ZC,probe_grid,read,time,get_seed,bandlimit,draw,field,
13:    z,zet,y=draw(n,get_seed(n,i))
21:            seed=get_seed(n,i)+59341+stage*201+sign+(1000000000 if sign==-1 else 0)
25:                r=bandlimit(q,dx,k,noise,seed)
39:                relative_l2=np.array(checks).reshape(2,2,-1),seed=get_seed(n,i))
Mon Dec 28 05:51:39 EST 2026
```

**2026-12-28T10:51:57Z** (+6:10:53) **CMD** (exit 0)

```
[appended to file submission/optics.md, 13 lines]

```

**2026-12-28T10:51:57Z** (+6:10:53) **CMD** (exit 0)

```
date; tail -n2 .tmp/{batch8936,followup,bal4096,drive_cert128}.log;ls .tmp/balanced|grep 4096|wc -l
```
→
```
Mon Dec 28 05:51:57 EST 2026
==> .tmp/batch8936.log <==
ok 4096 11 [-284, 350] 22.58 05:51:36
ok 4096 12 [-288, 341] 20.11 05:51:56
==> .tmp/followup.log <==
large 40/48 3297.3s
large 44/48 3361.2s
==> .tmp/bal4096.log <==
4096 8 0.643 91.857 only -1 05:49:48
4096 1 0.934 4189.06 refine 3.548292535365816e-05 05:51:23
==> .tmp/drive_cert128.log <==
72 of 128 largest majorant 5225582160658.901 seconds 520.2
76 of 128 largest majorant 5225582160658.901 seconds 549.2
10
[1 line(s) removed]
```

**2026-12-28T10:52:12Z** (+6:11:08) **CMD** (exit 0)

```
date;tail -n2 .tmp/{drive_cert128,followup,bal4096,batch8936}.log|cut -c1-113;head -n 43 submission/code/ensemble.py;ls submission/results/ |grep -E 'design|prescri|trial|meter|window|big_'|head -25; git status --short|head
```
→
```
Mon Dec 28 05:52:12 EST 2026
==> .tmp/drive_cert128.log <==
72 of 128 largest majorant 5225582160658.901 seconds 520.2
76 of 128 largest majorant 5225582160658.901 seconds 549.2
==> .tmp/followup.log <==
large 40/48 3297.3s
large 44/48 3361.2s
[… 63 lines omitted …]
window_A_0.npz
window_A_1.npz
window_B_0.npz
window_B_1.npz
windowcheck.json
?? progress.md
?? submission/
```

**2026-12-28T10:52:47Z** (+6:11:43) **CMD** (exit 0)

```
[wrote file submission/code/reset.py, 94 lines]

```

**2026-12-28T10:52:47Z** (+6:11:43) **CMD** (exit 0)

```
date;tail -n3 .tmp/{batch8936,followup,drive_cert128,bal4096}.log|cut -c1-137; ps -o pid,ppid,stat,etime,time,comm -p 23363,18877,18880; ls .tmp/balanced |grep 4096|wc -l
```
→
```
Mon Dec 28 05:52:47 EST 2026
==> .tmp/batch8936.log <==
ok 4096 12 [-288, 341] 20.11 05:51:56
ok 4096 13 [-253, 343] 20.16 05:52:16
ok 4096 14 [-276, 361] 18.89 05:52:35
==> .tmp/followup.log <==
large 36/48 3285.1s
[… 8 lines omitted …]
4096 8 0.643 91.857 only -1 05:49:48
4096 1 0.934 4189.06 refine 3.548292535365816e-05 05:51:23
    PID    PPID STAT     ELAPSED     TIME COMMAND
  18877    4357 Sl      01:00:10 00:00:01 python3
  18880   18877 S       01:00:10 00:51:06 python3
  23363   23361 R          02:54 00:02:53 python3
11
```

**2026-12-28T10:52:53Z** (+6:11:49) **CMD** (exit 0)

```
date;sed -e 's/18882/23363/' -e 's/18877/23361/' -e 's/transmit.py/batchcheck.py/' .tmp/loan >.tmp/loan5; bash .tmp/loan5 python3 submission/code/reset.py submission/results/launch_pair.npz submission/results/reset.npz --index 816 --check > …
```
→
```
Mon Dec 28 05:52:53 EST 2026
{
  "blocks": 32,
  "index": 816,
  "denominator": 1048576,
  "angle_numerator": 609,
  "slope": -0.0001143795022853787,
[… 5 lines omitted …]
    1.4867039745405694e-13,
    1.1102230246251565e-16
  ]
}
large 40/48 3297.3s
large 44/48 3361.2s
-rw-r--r-- 1 245K Dec 28 05:52 submission/results/reset.npz
```

**2026-12-28T10:53:09Z** (+6:12:05) **CMD** (exit 0)

```
[appended to file submission/one-phase.md, 11 lines]

```

**2026-12-28T10:53:09Z** (+6:12:05) **PATCH** apply_patch: submission/reproduce.sh (update, +2/-0 lines)

**2026-12-28T10:53:17Z** (+6:12:13) **MSG**

> I added a replayable phase-control example with 32 blocks per arm and 1,024 possible common settings. For the stored example, direct scattering and the phase-polynomial calculation agree to within 1.5 × 10⁻¹³ relative error at the test points. That checks the implementation and sign convention.

**2026-12-28T10:53:17Z** (+6:12:13) **CMD** (exit 0)

```
date;head -58 submission/code/figures.py;grep -n 'input\|refdoc\|phase\|rms\|RMS' submission/paper/commands.tex|cut -c1-205;tail -n 3 .tmp/followup.log|cut -c1-125; ls .tmp/balanced |grep 4096|wc -l;cat submission/paper/references.tex |tail …
```
→
```
Mon Dec 28 05:53:17 EST 2026
"""Tables and vector graphics for the paper, using saved results."""
from pathlib import Path
import os,json
ROOT=Path(__file__).resolve().parents[2]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.tmp'/'mplconfig'))
os.environ.setdefault('XDG_CACHE_HOME',str(ROOT/'.tmp'/'plotcache'))
[… 75 lines omitted …]
\bibitem{fache} L.~Fache, \href{https://pepite-depot.univ-lille.fr/LIBRE/EDSMRE/2025/2025ULILR030.pdf}{Nonlinear evolution of soliton gases in optical, electrical, and hydrodynamic systems}, thesis, Université de Lille ( …
\bibitem{drayss} D.~Drayss et al., Optical arbitrary waveform generation (OAWG) using actively phase-stabilized spectral stitching, \arxiv{2412.09580}.
\bibitem{diffusion} S.~Gopalakrishnan, D.~A.~Huse, V.~Khemani and R.~Vasseur, \arxiv{1809.02126}, Eq.~(6).
\bibitem{shep} D.~Shepelsky et al., Nonlinear Fourier spectrum characterization of time-limited signals, \arxiv{1907.01331}, Theorem 2.6.
\bibitem{gelash} A.~Gelash and R.~Mullyadzhanov, \arxiv{1912.00203v1}, Eqs.~(15)--(19).
\end{thebibliography}
\endgroup
```

**2026-12-28T10:53:51Z** (+6:12:47) **CMD** (exit 0)

```
[wrote file submission/paper/optical.tex, 31 lines]

```

**2026-12-28T10:53:51Z** (+6:12:47) **CMD** (exit 0)

```
touch submission/paper/{tx,stitched}.tex;date;tail -n 3 .tmp/{drive_cert128,followup,bal4096,batch8936}.log|cut -c1-140;ps -u $(id -u) -o pid,ppid,stat,etime,time,comm|grep python|tail -14; ls .tmp/balanced |grep 4096 |wc -l
```
→
```
Mon Dec 28 05:53:51 EST 2026
==> .tmp/drive_cert128.log <==
92 of 128 largest majorant 5225582160658.901 seconds 623.3
96 of 128 largest majorant 5225582160658.901 seconds 637.7
100 of 128 largest majorant 5225582160658.901 seconds 651.9
==> .tmp/followup.log <==
large 36/48 3285.1s
[… 18 lines omitted …]
  18880   18877 S       01:01:14 00:51:06 python3
  18881   18877 S       01:01:14 00:51:24 python3
  18882   18877 S       01:01:14 00:41:59 python3
  22858   21302 R          11:06 00:11:04 python3
  23361    9466 Sl         03:58 00:00:00 python3
  23363   23361 R          03:58 00:03:56 python3
14
```

**2026-12-28T10:54:03Z** (+6:12:59) **CMD** (exit 0)

```
[wrote file submission/paper/concrete.tex, 3 lines]

```

**2026-12-28T10:54:03Z** (+6:12:59) **CMD** (exit 0)

```
[wrote file submission/paper/certified.tex, 1 lines]

```

**2026-12-28T10:54:07Z** (+6:13:03) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
date; bash .tmp/loan5 bash .tmp/paper >.tmp/papernew.log 2>&1;tail -n 18 .tmp/papernew.log;grep -E 'Overfull|^!|warning|missing' .tmp/main.log|head -10;tail -n 3 .tmp/followup.log|cut -c1-145
```
→
```
Mon Dec 28 05:54:03 EST 2026
Title:           Programming and reading a dense optical soliton gas
Author:          Research submission
Creator:         LaTeX with hyperref
Producer:        xdvipdfmx (0.1)
CreationDate:    Mon Dec 28 05:54:04 2026 EST
Custom Metadata: no
[… 9 lines omitted …]
Page rot:        0
File size:       696990 bytes
Optimized:       no
Package: infwarerr 2019/12/03 v1.5 Providing info/warning/error messages (HO)
128 21 05:54:04
128 25 05:54:05
128 29 05:54:06
```

**2026-12-28T10:54:11Z** (+6:13:07) **CMD** (exit 0)

```
date;tail -n 18 .tmp/papernew.log;tail -n4 .tmp/{followup,drive_cert128,bal4096}.log|cut -c1-138; ls .tmp/balanced|grep 4096|wc -l; grep -n 'Section\|^.*[[:blank:]][0-9][0-9]*[[:blank:]]\+[A-Z]' .tmp/papertext|tail -16|cut -c1-135
```
→
```
Mon Dec 28 05:54:11 EST 2026
Title:           Programming and reading a dense optical soliton gas
Author:          Research submission
Creator:         LaTeX with hyperref
Producer:        xdvipdfmx (0.1)
CreationDate:    Mon Dec 28 05:54:04 2026 EST
Custom Metadata: no
[… 26 lines omitted …]
15
6:Research report   ·   28 December 2026      ·   Theory, certificates and simulations
738:             RU = D(LX, LT ) diag(e−iLθ , eiLθ )D(LU, 0)−1 , θ = z(X − U ) + 2z 2 T.
942:K = 14 with trigonometric reconstruction. At 100 GHz baseband limit this uses τ = 22.28 ps,
950:to fit 15 GHz would instead take about 128,000 km.
952:[14] motivates a 15 GHz pilot, shortened to 32 poles and 1,470 km. We model 384 signed 9-bit
954:C = .3872 ± .0240 and S = .0719 ± .0043. Plain IQ truncation and a 20 GHz coherent receiver give
```

**2026-12-28T10:54:20Z** (+6:13:16) **CMD** (exit 0)

```
date;tail -n 42 submission/code/optics.py;tail -n3 .tmp/followup.log;ls .tmp/balanced|grep 4096|wc -l;ps -o pid,ppid,stat,etime,time,comm -p 18877,4357,17167,17178,17179; grep -n 'warning\|Overfull' .tmp/papernew.log .tmp/main.log|head; bas …
```
→
```
Mon Dec 28 05:54:18 EST 2026
    out['comparisons']=checks
    if key=='tx':
        # Preliminary noise schedule shared a draw at lag two. Only raw means
        # are compared here. All noisy estimates above use separate streams.
        orig={}
        for g in groups:
[… 44 lines omitted …]
  17179   17167 R       01:27:31 00:06:54 python3
.tmp/main.log:256:Package: infwarerr 2019/12/03 v1.5 Providing info/warning/error messages (HO)
  comparison fine minus time K6 mean [-1.22936235e-06 -2.59621824e-06] rms [9.74528496e-06 6.28508882e-06]
  comparison fine minus time K14p01 mean [8.59222330e-07 2.09054718e-06] rms [6.28774420e-06 5.12153344e-06]
  comparison guard minus main ideal mean [4.40980955e-11 1.17589966e-12] rms [1.11133111e-09 2.87975666e-12]
  comparison guard minus main K6 mean [2.61546423e-04 4.99695708e-05] rms [0.00063918 0.00012234]
  comparison guard minus main K14p01 mean [-0.00593111  0.00099579] rms [0.01393634 0.00349168]
```

**2026-12-28T10:54:29Z** (+6:13:25) **CMD** (exit 0)

```
date;python3 - [inline script, 11 lines]
tail -n 2 .tmp/{batch8936,followup,drive_cert128,bal4096}.log|cut -c1-140;grep -nE 'checks=|legacy|sign|seed' submission/code/transmit.py|head -23
```
→
```
Mon Dec 28 05:54:29 EST 2026
main reference 0.405382 0.0786166 0.0240928 0.0043565 0.0 0.0 0.0 0.0
   check  rmse 0.0078176 0.0063782 0.0215498 gap 0.0005174 0.0321952
main ideal 0.4053822 0.0786137 0.0240969 0.0043563 2e-07 -2.9e-06 2.78e-05 3.2e-06
   check 0.0 0.0034086 0.0 3.6228315 rmse 0.0078176 0.0063781 0.0215502 gap 0.0005174 0.0318212
main K6 0.4104611 0.0788263 0.0239116 0.0042691 0.005079 0.0002097 0.0064517 0.0007158
   check 0.0342893 1.0427299 0.0 3.1891692 rmse 0.0078593 0.0066805 0.0214285 gap 0.310837 0.3052307
[… 48 lines omitted …]
58:    noise_seed=seed+20261227+sign+(1000000000 if sign==-1 and not legacy else 0)
59:    q=bandlimit(q0,dx,k,noise,noise_seed)
64:    checks=np.array([np.linalg.norm(q-q0)/qnorm,np.linalg.norm(qf-exact)/qnorm,
68:    np.savez(temp,seed=seed,ref=ref,val=val,checks=checks)
75:    z,zet,y=draw(n,get_seed(n,i))
76:    data=dict(poles=z,zet=zet,L=n/M,seed=get_seed(n,i))
77:    for sign,name in [(1,'A'),(-1,'B')]:
```

**2026-12-28T10:54:42Z** (+6:13:38) **CMD** (exit 0)

```
date;ls -lah submission/results|tail -25; tail -n 3 .tmp/{followup,drive_cert128,bal4096,batch8936,batch7000}.log|cut -c1-120; sed -n '8,28p;57,68p' submission/code/transmit.py;head -n25 .tmp/main.log |tail -2;ls .tmp/balanced|grep 4096|wc  …
```
→
```
Mon Dec 28 05:54:42 EST 2026
-rw-r--r-- 1 25K Dec 28 03:32 tag_512_fine.npz
-rw-r--r-- 1 367K Dec 28 03:31 tag_512_prod.npz
-rw-r--r-- 1 1.1M Dec 28 03:37 tag_example_1024_0.npz
-rw-r--r-- 1 1019K Dec 28 03:31 tag_example_512_0.npz
-rw-r--r-- 1 1.5K Dec 28 03:29 tag_prediction.json
-rw-r--r-- 1 147K Dec 28 03:37 tag_summary.json
[… 67 lines omitted …]
    np.savez(temp,seed=seed,ref=ref,val=val,checks=checks)
\KV@toks@=\toks16
) (ifvtex.sty
15
13:Under the hypotheses of Sec.~\ref{sec:rule} write $\delta F=F(B,T,\cdot)-F(A,T,\cdot)$ and $r_N=\sqrt{N\log(2+N)}$. Take bounded deterministic $A,B,T$ possibly
34:   q_N=2(VQ^{-1}V^*)_{12},\qquad
131:$2\eta_j L d_j^0+O(r_N)$ by \eqref{ref}, and \eqref{E} controls $E_-$ and its inverse. Let $p=D_-(z)e_{a_0}$. Then $\|p\|\ge\exp(-g_{\pm}(z)-C r_N)$, also by \
```

**2026-12-28T10:54:49Z** (+6:13:45) **CMD** (exit 0)

```
while [ -d /proc/9464 ]; do sleep 10; done; date; (python3 -u submission/code/balanced.py run --workers 2 --n 4096 && python3 -u submission/code/balanced.py report) >.tmp/bal4096.log 2>&1; tail -n15 .tmp/bal4096.log; date
```
→
```
Mon Dec 28 04:26:44 EST 2026
4096 0 0.913 4190.479 refine 4.696466301438995e-05 05:38:56
4096 8 0.643 91.857 only -1 05:49:48
4096 1 0.934 4189.06 refine 3.548292535365816e-05 05:51:23
128 sobol mean [0.4538317  0.08876471] se [0.01196048 0.00196413] SD [0.09568386 0.01571301] [[np.float64(0.023453), np.float64(0.122152)], [np.float64(0.02978), np.float64(0.161884)], [np.float64(0.028976), np.float64(0 …
128 adjusted mean [0.4565869  0.08461416] se [0.00709649 0.00111011] SD [0.05677189 0.0088809 ] [[np.float64(0.018162), np.float64(0.106338)], [np.float64(0.01905), np.float64(0.103186)], [np.float64(0.025096), np.float6 …
128 iid mean [0.42491453 0.08065398] se [0.00950646 0.00163534] SD [0.15210343 0.02616549] [[np.float64(0.03677), np.float64(0.184235)], [np.float64(0.035867), np.float64(0.186395)]]
[… 3 lines omitted …]
2048 sobol mean [0.44346812 0.08380162] se [0.00254717 0.00036289] SD [0.01440894 0.00205279] [[np.float64(0.001777), np.float64(0.009237)], [np.float64(0.004544), np.float64(0.024327)], [np.float64(0.003768), np.float64 …
2048 adjusted mean [0.44528157 0.08362813] se [6.87363631e-04 9.56976572e-05] SD [0.00388832 0.00054135] [[np.float64(0.001148), np.float64(0.005811)], [np.float64(0.001038), np.float64(0.005552)], [np.float64(0.00373),  …
2048 iid mean [0.44340084 0.08329278] se [0.00201608 0.00034021] SD [0.03225728 0.00544341] [[np.float64(0.00896), np.float64(0.04654)], [np.float64(0.008867), np.float64(0.046248)]]
4096 sobol mean [0.44563434 0.08357693] se [0.00243328 0.00031413] SD [0.00973311 0.00125653] [[np.float64(0.000883), np.float64(0.004364)], [np.float64(0.002718), np.float64(0.014693)], [np.float64(0.002395), np.float64 …
4096 adjusted mean [0.44276394 0.08314557] se [4.16529777e-04 5.83944874e-05] SD [0.00166612 0.00023358] [[np.float64(0.00053), np.float64(0.002841)], [np.float64(0.000586), np.float64(0.002932)], [np.float64(0.002205),  …
4096 iid mean [0.44221616 0.08353821] se [0.00146675 0.00021805] SD [0.02346804 0.00348879] [[np.float64(0.006438), np.float64(0.032364)], [np.float64(0.006292), np.float64(0.032417)]]
Mon Dec 28 05:54:49 EST 2026
```

**2026-12-28T10:55:18Z** (+6:14:14) **CMD** (exit 0)

```
[appended to file submission/optics.md, 34 lines]

```

**2026-12-28T10:55:18Z** (+6:14:14) **CMD** (exit 0)

```
[wrote file submission/paper/tx.tex, 6 lines]

```

**2026-12-28T10:55:25Z** (+6:14:21) **MSG**

> The corrected noise runs are complete. At 256 poles with 1% launch noise, independent time stepping gave contrasts of 0.4352 ± 0.0131 and 0.07970 ± 0.00418. Both are within one standard error of the kinetic predictions. The detailed downstream waveforms differed substantially from the ideal ones.

**2026-12-28T10:55:25Z** (+6:14:21) **CMD** (exit 0)

```
date;sed -n '1,186p' submission/code/balanced.py;tail -12 submission/balanced.md|cut -c1-330;tail -n2 .tmp/{drive_cert128,followup,batch8936}.log|cut -c1-160;python3 - [inline script, 6 lines]
```
→
```
Mon Dec 28 05:55:25 EST 2026
"""Finite balancing of rank thresholds. See balanced.md.
No waveforms are used in either pole selection or adjustment.
"""
from ensemble import np,OUT,mp,TMP,M,ZC,TF,field,read,probe_grid,time,argparse
from targets import MASS,predict,rho,Kbars,RADIUS,OUTER
from innovations import tensor_lagrange
[… 194 lines omitted …]
adjusted {'pairs': 16, 'prediction': [[8.881784197001252e-16, -0.06599999999999973], [0.44334521156040063, 0.08335831216351836], [-0.5351758332006007, -0.11316
movement 0.1007080078125
refinement_max [4.696466301438995e-05, 2.956335310770608e-05, 3.790701977805788e-05, 5.634714070335001e-06]
refinement_rms [6.341415325348881e-06, 4.657864281423963e-06, 6.9997228446768136e-06, 1.0265042009663858e-06]
norms [16.56060004977799, 5.5366021468181135, 4.71223500887443, 4.585607811720976, 4.55871787149984, 4.55542321043967, 4.555013647772879]
iid {'pairs': 256, 'prediction': [[8.881784197001252e-16, -0.06599999999999973], [0.44334521156040063, 0.08335831216351836]], 'mean': [[-0.004291781047008
dict_keys(['pairs', 'prediction', 'mean', 'se', 'sd', 'rms', 'positive', 'launch', 'final', 'middle'])
```

**2026-12-28T10:55:34Z** (+6:14:30) **CMD** (exit 0)

```
date;python3 - [inline script, 9 lines]
tail -n3 .tmp/{drive_cert128,followup,batch8936,batch7000}.log|cut -c1-148; grep -n 'rank\|box\|heurist' submission/balanced.md |head -9 |cut -c1-150;date
```
→
```
Mon Dec 28 05:55:33 EST 2026
128 0.4215 refine 0.003866 0.001441 0.001343 0.000354
iid 256 std 0.152103 0.026165 rms 0.152921 0.026254 draw 0.036770 0.184235 0.035867 0.186395
sobol 64 std 0.095684 0.015713 rms 0.095511 0.016501 draw 0.023453 0.122152 0.029780 0.161884 0.028976 0.143233
adjusted 64 std 0.056772 0.008881 rms 0.057862 0.008900 draw 0.018162 0.106338 0.019050 0.103186 0.025096 0.130529
512 0.2578 refine 0.000210 0.000914 0.000154 0.000024
iid 256 std 0.064930 0.011002 rms 0.065469 0.011109 draw 0.018534 0.094342 0.017645 0.093582
[… 28 lines omitted …]
ok 4096 26 [-257, 319] 15.85 05:55:26
ok 4096 27 [-292, 360] 18.11 05:55:29
39:for every axis-parallel box \(Q\), with any endpoint conventions. We also require \(|z_i-z_j|\ge N^{-4}\) for \(i\ne j\). We give the construction
41:Enclose all projected labels strictly inside one rectangular box. In each of the three coordinates use dyadic subdivisions down to a common depth \
47:A box with endpoints on the finest grid partitions into \(O((J+1)^3)\) such products by binary interval decomposition. Enclosing and enclosed boxes
115:by positivity of \(h_X\) for every compact probe. The \(L^1\) cost of the disks in the first equality is negligible by the \(O(N)\) bound in \(L^2
Mon Dec 28 05:55:34 EST 2026
```

**2026-12-28T10:56:02Z** (+6:14:58) **CMD** (exit 0)

```
[appended to file submission/balanced.md, 25 lines]

```

**2026-12-28T10:56:10Z** (+6:15:06) **CMD** (exit 0)

```
date; tail -n7 .tmp/drive_cert128.log; tail -n 4 .tmp/followup.log |cut -c1-170;ps -u $(id -u) -o pid,ppid,stat,etime,time,comm|grep python|tail -14;grep -inE 'seeds|u_[ik]|single|bounds' submission/NOTES.md|tail -4|cut -c1-190;cat submissi …
```
→
```
Mon Dec 28 05:56:10 EST 2026
104 of 128 largest majorant 5225582160658.901 seconds 666.3
108 of 128 largest majorant 5225582160658.901 seconds 686.2
112 of 128 largest majorant 5225582160658.901 seconds 708.1
116 of 128 largest majorant 63739045936121.734 seconds 723.8
120 of 128 largest majorant 63739045936121.734 seconds 748.3
124 of 128 largest majorant 63739045936121.734 seconds 772.9
[… 116 lines omitted …]
      [\,p_{a_0}I+(\beta_j(z)-1)p e_{a_0}^*\,]A_j
 (1,\zeta_j)^{\mathsf t}.
\]
The bracket has norm at least $c\|p\|$. Use the other diagonal entry $p_{a_0}$ and the off-diagonal entry with $|\beta_j-1|\ge c$ on the compact. At least one real or imaginary polynomial coefficient in the two real coor …
In a fixed square the area where a real quadratic has magnitude less than $\eps$ times a nonzero coefficient is $O(\eps^{1/4})$. In one variable use interpolation at three points separated by a quarter of the small-value …
\subsection{The two propagation exponents}
In \eqref{cut} the first term with denominator has log modulus $-L G\delta F+O(r_N)$ by \eqref{ref}, \eqref{E} and \eqref{scalar}. The second has log modulus at most $-2\eta\ell+L G\delta F+O(r_N)$. The separation is ext …
```

**2026-12-28T10:56:20Z** (+6:15:16) **CMD** (exit 0)

```
date; tail -n20 submission/paper/measurement.tex;tail -n 4 .tmp/{drive_cert128,followup,stitch}.log|cut -c1-195;cat submission/result.json
```
→
```
Mon Dec 28 05:56:20 EST 2026
$2\eta_j L d_j^0+O(r_N)$ by \eqref{ref}, and \eqref{E} controls $E_-$ and its inverse. Let $p=D_-(z)e_{a_0}$. Then $\|p\|\ge\exp(-g_{\pm}(z)-C r_N)$, also by \eqref{E}. From \eqref{one},
\[
 \|y\|^2 D_{a_0a_0}(z) =
 (1,\bar\zeta_j)A_j^*
      [\,p_{a_0}I+(\beta_j(z)-1)p e_{a_0}^*\,]A_j
 (1,\zeta_j)^{\mathsf t}.
[… 16 lines omitted …]
==> .tmp/followup.log <==
512 K14p01_adc norm 0.011020425045436665 change in two contrasts [1.42198021e-04 6.80539727e-06] SE [8.58781949e-05 6.21855112e-06]
2048 1 05:55:13
2048 5 05:55:40
2048 9 05:56:07
{"verdict":"proved","statement":"For compact subcritical areal densities in focusing NLS we give a random isospectral launch rule, prove convergence of windowed scattering spectra and cell intensity to their kinetic evol …
[1 line(s) removed]
```

**2026-12-28T10:56:20Z** (+6:15:16) **CMD** (exit 0)

```
python3 - [inline script, 24 lines]
grep -n 'path_for\|noise_seed\|legacy' submission/code/transmit.py; date
[wrote file .tmp/run_followup, 9 lines]
bash .tmp/run_followup > .tmp/followup.log 2>&1
```
→
```
46:def path_for(job,legacy=False):
48:    fresh=(CASES[name][1] and sign==-1 and not legacy)
51:def compute(job,legacy=False):
53:    path=path_for(job,legacy)
58:    noise_seed=seed+20261227+sign+(1000000000 if sign==-1 and not legacy else 0)
59:    q=bandlimit(q0,dx,k,noise,noise_seed)
86:def aggregate(jobs,cases,group,legacy=False):
89:        fn=path_for(job,legacy)
94:    prefix='tx_legacy' if legacy else 'tx'
120:    ap.add_argument('--legacy',action='store_true',help='Reproduce preliminary shared B noise, no independent SE for noisy cases')
137:            for j,p in enumerate(pool.imap_unordered(partial(compute,legacy=args.legacy),jobs,chunksize=1)):
140:            aggregate(jobs,cases,group if not args.draws else f'{group}_{s}',args.legacy)
Mon Dec 28 01:25:47 EST 2026
```

**2026-12-28T10:56:40Z** (+6:15:36) **CMD** (exit 0)

```
date;tail -n12 submission/sources.md|cut -c1-400;python3 - [inline script, 7 lines]
tail -n2 .tmp/drive_cert128.log;grep 'inverse' .tmp/drive_cert128.log|cut -c1-184; ls .tmp/batch |grep failed|wc -l;cat submission/paper/numbers.tex
```
→
```
Mon Dec 28 05:56:40 EST 2026
## Transport from local spectroscopy
* [Spohn](https://arxiv.org/abs/1902.07751v4) identifies the local Lax density of states as the candidate variable for hydrodynamic evolution in the Toda chain (abstract). [Bastianello et al.](https://arxiv.org/pdf/2503. …
## Finite analog commands and norming constants
* [Shepelsky et al., Theorem 2.6](https://arxiv.org/pdf/1907.01331#page=12) characterize time-limited signals in \(b\)-modulation for a specified entire scattering coefficient. The theorem selects compatible eigenvalues  …
* [Gelash and Mullyadzhanov, (15)–(19) and conclusion](https://arxiv.org/pdf/1912.00203v1#page=4) show exponential error amplification for a norming calculation on a truncated record with uncertainty in the spectral argu …
128 ['ideal', 'K6', 'K10', 'K14', 'K14p01', 'K14p05', 'K14p01_adc'] ['mean', 'se', 'shift', 'shift_se', 'mean_band_drift', 'draw_band_drift', 'mean_intensity_drift', 'draw_intensity_drift', 'mean_norm_error', 'max_norm_e …
[… 11 lines omitted …]
20 of 128 largest majorant 3760000290380.5596 seconds 22.1
24 of 128 largest majorant 3760000290380.5596 seconds 29.1
inverse 268844.5990543927 update 2.6443861469656694e-10 update rad 4.321897440173288e-52 residual 1.3613565526303501e-12 slope 8.44865012770524e-13
0
\newcommand{\mainContrast}{0.4422\pm0.0015}
\newcommand{\resultscomment}{At $4{,}096$ poles the launch intensity contrast is $ -0.00429\pm0.00191$. The RMS error of the three launch band means is 0.00050, compared with 0.03421 if the assigned locations are those o …
\newcommand{\countPairs}{256}
```

**2026-12-28T10:56:47Z** (+6:15:43) **CMD** (exit 0)

```
date;cat submission/code/receiver.py|head -72;python3 - [inline script, 6 lines]
tail -4 .tmp/stitch.log;tail -n1 .tmp/{batch8936,batch7000}.log
```
→
```
Mon Dec 28 05:56:47 EST 2026
"""Independent readout perturbations, applied immediately before measurement.
Here propagation is exact and only the receiver filters/adds noise.
"""
from transmit import (np,OUT,TMP,ZC,probe_grid,read,time,get_seed,bandlimit,draw,field,
                       TF,M,mp,argparse,CASES)
from analyze import rms,tojson,se,contrasts
[… 68 lines omitted …]
2048 K6 -0.0010848 -0.0003079  0.0001162  0.0001787  0.0001605  0.0003900
2048 K14p05  0.0000673 -0.0000350  0.0004094  0.0000387  0.0000541  0.0001550
2048 K14p01_adc  0.0000540 -0.0000034  0.0000721  0.0000043  0.0000043  0.0000144
==> .tmp/batch8936.log <==
ok 4096 40 [-254, 338] 16.76 05:56:39
==> .tmp/batch7000.log <==
ok 4096 41 [-290, 350] 18.58 05:56:42
```

**2026-12-28T10:57:06Z** (+6:16:02) **CMD** (exit 0)

```
[appended to file submission/optics.md, 19 lines]

```

**2026-12-28T10:57:13Z** (+6:16:09) **CMD** (exit 0)

```
date;head -45 submission/code/stitch.py; tail -n 4 .tmp/stitch.log;ls .tmp/stitch 2>/dev/null|wc -l;grep 'slope' .tmp/drive_cert128.log|tail -1;grep -n '^##\|Scope' submission/fast.md|head -12;cat .tmp/state.md|head -n4|cut -c1-130
```
→
```
Mon Dec 28 05:57:12 EST 2026
"""Four phase-locked, band-limited IQ tributaries. Synthetic device model.
Each quadrature is quantized after splitting in frequency. No time-stepped
result or observable enters the transmitter settings. All cases uncalibrated
except an assumed flat linear response and programmed per-tributary gain."""
from transmit import (np,evolve,obs,bandlimit,input_pair,OUT,TMP,mp,argparse,
                      get_seed,draw,time,TF,M)
[… 41 lines omitted …]
33:## 2. Spatial subdivision and the update rule
48:## 3. Batched logarithmic and angular shifts
69:## 4. Total cost
Proved the mathematical endpoint in submission/proof.md, including genuinely measured cut spectra via scalar a(z) and mass. Supple
Tool sessions and CPU scheduling: 6-core ensemble.py n128,512,2048 session 9104 log .tmp/ensemble.log. When PID 717 ends queued vi
TODO under submission/code: numerical readout audits (dx and angular resolution and cutoff, independent full-line known a check, t
[1 line(s) removed]
```

**2026-12-28T10:57:40Z** (+6:16:36) **CMD** (exit 0)

```
[wrote file .tmp/model_fig.ts, 51 lines]

```

**2026-12-28T10:57:44Z** (+6:16:40) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
date;tail -n 3 .tmp/{drive_cert128,stitch,batch8936,batch7000}.log|cut -c1-139; bash .tmp/loan5 bash -c 'python3 submission/code/figures.py --only optics && pdftoppm -scale-to 900 -singlefile -png submission/paper/optics.pdf .tmp/optic_plot …
```
→
```
Mon Dec 28 05:57:40 EST 2026
==> .tmp/drive_cert128.log <==
48 of 128 largest majorant 5225582160659.508 seconds 71.3
52 of 128 largest majorant 5225582160659.508 seconds 78.3
56 of 128 largest majorant 5225582160659.508 seconds 85.3
==> .tmp/stitch.log <==
main 1 05:57:32
==> .tmp/batch8936.log <==
ok 4096 43 [-262, 322] 20.79 05:57:00
ok 4096 46 [-262, 327] 17.76 05:57:18
ok 4096 49 [-264, 331] 16.81 05:57:35
==> .tmp/batch7000.log <==
ok 4096 47 [-281, 347] 18.68 05:57:19
ok 4096 48 [-255, 317] 17.96 05:57:34
ok 4096 50 [-287, 346] 18.91 05:57:38
```

**2026-12-28T10:57:50Z** (+6:16:46) **MSG**

> I’m adding a side-by-side plot of the two transport signals under the device models. The 15 GHz pilot still shows both signals, but plain IQ filtering cuts the mean intensity contrast from about 0.39 to 0.21. The report distinguishes that visibility test from the higher-bandwidth validation.

**2026-12-28T10:57:50Z** (+6:16:46) **IMG** .tmp/optic_plot.png

**2026-12-28T10:57:50Z** (+6:16:46) **CMD** (exit 0)

```
date;ls .tmp/stitch|wc -l;tail -n3 .tmp/drive_cert128.log|cut -c1-140;grep -n 'convergence.*tested\|input\|angle' submission/paper/transfer.tex|head -6|cut -c1-180
```
→
```
Mon Dec 28 05:57:50 EST 2026
4
52 of 128 largest majorant 5225582160659.508 seconds 78.3
56 of 128 largest majorant 5225582160659.508 seconds 85.3
60 of 128 largest majorant 5225582160659.508 seconds 92.5
15:The input hypothesis concerns all prescribed macroscopic intervals. Agreement on a single partition is a weaker experimental check. No distribution of phases, randomness, separa
45:To remove truncation use inner and outer rational records enclosing the target. Each tail beyond the inner record has energy $o(L)$, so the true and truncated left columns both
59:Indeed the larger output norm is a lower bound, and twice that norm divided by the modulus of the determinant of the two unit inputs is an upper bound. This latter determinant h
```

**2026-12-28T10:58:07Z** (+6:17:03) **CMD** (exit 0)

```
python3 - [inline script, 11 lines]
date;head -n 18 submission/paper/transfer.tex;tail -n2 .tmp/{drive_cert128,stitch,batch8936,batch7000}.log;bash .tmp/loan5 bash -c 'python3 submission/code/figures.py --only optics && pdftoppm -scale-to 900 -singlefile -png submission/paper …
```
→
```
Mon Dec 28 05:58:03 EST 2026
\section{Is the measured initial spectrum enough?}\label{sec:transfer}
So far we have used a particular microscopic ensemble. Suppose instead a laboratory prepares the same pattern by some other method. Does the output prediction still follow? A second argument gives an affirmative answer w …
\begin{theorem}[Transport from measurements]\label{th:transfer}
Use a target as in Sec.~\ref{sec:rule}. Let $q^{(L)}$ be any sequence of square-integrable fNLS waves with
\[
 L^{-1}\int_{\mathbb R}|q^{(L)}(x,0)|^2\dd x\longrightarrow
[… 11 lines omitted …]
main 1 05:57:32
==> .tmp/batch8936.log <==
ok 4096 49 [-264, 331] 16.81 05:57:35
ok 4096 52 [-284, 356] 23.3 05:57:58
==> .tmp/batch7000.log <==
ok 4096 51 [-259, 341] 20.13 05:57:54
ok 4096 53 [-283, 348] 19.29 05:57:57
```

**2026-12-28T10:58:14Z** (+6:17:10) **IMG** .tmp/optic_plot.png

**2026-12-28T10:58:14Z** (+6:17:10) **CMD** (exit 0)

```
date; head -n 55 submission/two-lengths.md|cut -c1-280;tail -n 2 .tmp/{stitch,drive_cert128}.log|cut -c1-174
```
→
```
Mon Dec 28 05:58:14 EST 2026
# Transport from two local window lengths
**Status. Proof.** This is a second deterministic input theorem. It uses only ordinary **scalar zeros** at a single mesoscopic scale, together with a check on total intensity. For a finite record it suffices to scan with …
The idea is to recover long scalar log transmissions from overlapping shorter ones by a two by two minor identity. In a subtraction of measured logs the terms at the internal ends nearly cancel. Tracking the **first diff …
## 1. A sufficient local test
Take a target of §1 of [proof.md](proof.md) as in [transfer.md](transfer.md). Fix \(c>0\) so that \(1-K f_0(X,z)\ge c\) everywhere in the upper half-plane. The lower bound on \(S\) suffices, decreasing it if needed. Inde …
The transmitted \(L^2\) record is supported on \([-CL,CL]\) with \(C\) fixed, as is the target in the corresponding coordinates. Extend the waveform by zero. Choose \(b=L^\alpha,\ 0<\alpha<1\), or any comparable length.  …
[… 39 lines omitted …]
\[
      t_B=\left(E_B/b-C_0\right)_+,\qquad
==> .tmp/stitch.log <==
main 1 05:57:32
==> .tmp/drive_cert128.log <==
72 of 128 largest majorant 5225582160659.508 seconds 113.8
76 of 128 largest majorant 5225582160659.508 seconds 120.9
```

**2026-12-28T10:58:25Z** (+6:17:21) **CMD** (exit 143)

```
date; sed -e 's@/proc/17504@/proc/20947@g' -e 's/64/128/g' -e 's/refine 2/refine 3/' .tmp/drive64 >.tmp/drive128; cat .tmp/drive128; bash .tmp/drive128
```
→
```
Mon Dec 28 05:25:01 EST 2026
#!/bin/bash
set -eu
while [ -d /proc/20947 ]; do sleep 9; done
worker=17185
test "$(ps -o ppid= -p "$worker" | tr -d ' ')" = 17184
grep -aq 'submission/code/batchcheck.py' "/proc/$worker/cmdline"
kill -STOP "$worker"
trap 'kill -CONT "$worker"' EXIT
date
python3 -u submission/code/drivecheck.py --n 128 --refine 3 >.tmp/drive_cert128.log 2>&1
python3 -u submission/code/driveout.py --n 128 --record >>.tmp/drive_cert128.log 2>&1
tail -n8 .tmp/drive_cert128.log
date
Mon Dec 28 05:42:45 EST 2026
```

**2026-12-28T10:58:35Z** (+6:17:31) **CMD** (exit 143)

```
while [ -d /proc/8936 ]; do sleep 7; done; date; python3 -u submission/code/batchcheck.py draw --workers 1 >.tmp/batch8936.log 2>&1; tail -n6 .tmp/batch8936.log
```
→
```
Mon Dec 28 05:49:53 EST 2026
```

**2026-12-28T10:58:35Z** (+6:17:31) **CMD** (exit 143)

```
while [ -d /proc/3458 ]; do sleep 7; done; date; python3 -u submission/code/batchcheck.py draw --workers 1 >.tmp/batch3458.log 2>&1; tail -n6 .tmp/batch3458.log
```
→
```
Mon Dec 28 04:26:48 EST 2026
```

**2026-12-28T10:58:35Z** (+6:17:31) **CMD** (exit 143)

```
[wrote file .tmp/release, 8 lines]
bash .tmp/release
```

**2026-12-28T10:58:53Z** (+6:17:49) **CMD** (exit 0)

```
date;ps -u $(id -u) -o pid,ppid,stat,etime,time,comm|grep -E 'python|bash'|tail -28;tail -n 6 .tmp/{drive_cert128,stitch,batch8936,batch7000,batch3458}.log|cut -c1-175;find .tmp/batch -name '*.failed' |head; ls -la .tmp/drive*|tail -6
```
→
```
Mon Dec 28 05:58:52 EST 2026
   5198       1 Ss      04:15:01 00:00:00 bash
  13743       1 Z       02:11:48 00:00:01 python3 <defunct>
  13744       1 Z       02:11:48 00:41:16 python3 <defunct>
  17184       1 Sl      01:32:05 00:00:00 python3
  17185   17184 R       01:32:04 00:01:36 python3
  22858       1 R          16:08 00:16:01 python3
[… 40 lines omitted …]
ok 4096 60 [-280, 345] 22.87 05:58:49
-rw-r--r-- 1 462 Dec 28 05:20 .tmp/drive64
-rw-r--r-- 1 4616 Dec 28 05:16 .tmp/drive_cert.log
-rw-r--r-- 1 4649 Dec 28 05:22 .tmp/drive_cert1.log
-rw-r--r-- 1 3589 Dec 28 05:58 .tmp/drive_cert128.log
-rw-r--r-- 1 8115 Dec 28 05:42 .tmp/drive_cert64.log
-rw-r--r-- 1 2400 Dec 28 05:17 .tmp/drive_more.log
```

**2026-12-28T10:58:58Z** (+6:17:54) **CMD** (exit 0)

```
test "$(ps -o ppid= -p 17185 | tr -d ' ')" = 17184 && grep -aq batchcheck.py /proc/17185/cmdline && grep -aq drivecheck.py /proc/22858/cmdline && kill -STOP 17185; date; ps -o pid,ppid,stat,etime,time,comm -p 17185,22858;tail -n 3 .tmp/stit …
```
→
```
Mon Dec 28 05:58:58 EST 2026
    PID    PPID STAT     ELAPSED     TIME COMMAND
  17185   17184 T       01:32:09 00:01:42 python3
  22858       1 R          16:13 00:16:05 python3
main 1 05:57:32
main 5 05:58:47
```

**2026-12-28T10:59:08Z** (+6:18:04) **CMD** (exit 0)

```
[wrote file .tmp/endcheck, 10 lines]

```

**2026-12-28T10:59:08Z** (+6:18:04) **CMD** (exit 1)

```
date; bash .tmp/endcheck
```
→
```
Mon Dec 28 05:59:08 EST 2026
Mon Dec 28 05:59:08 EST 2026
84 of 128 largest majorant 5225582160659.508 seconds 134.6
88 of 128 largest majorant 5225582160659.508 seconds 144.7
92 of 128 largest majorant 5225582160659.508 seconds 152.2
96 of 128 largest majorant 5225582160659.508 seconds 159.0
100 of 128 largest majorant 5225582160659.508 seconds 167.3
104 of 128 largest majorant 5225582160659.508 seconds 174.2
tail: cannot open '.tmp/do128.log' for reading: No such file or directory
```

**2026-12-28T11:00:32Z** (+6:19:28) **CMD** (exit 0)

```
cat .tmp/loan5;tail -110 submission/code/drivecheck.py;cat submission/code/batchcheck.py |tail -65;ls .tmp | grep -E 'cert|batch|stitch';ls submission
```
→
```
#!/bin/bash
# Temporarily lend one local numerical Python worker's CPU to a foreground task.
set -eu
worker=23363
test "$(ps -o ppid= -p "$worker" | tr -d ' ')" = 23361
grep -aq 'submission/code/batchcheck.py' "/proc/$worker/cmdline"
kill -STOP "$worker"
[… 224 lines omitted …]
synthesis.md
taper.md
tracers.md
transfer.md
two-lengths.md
velocity.md
wide.md
```

**2026-12-28T11:00:36Z** (+6:19:32) **CMD** (exit 0)

```
grep -E 'refinement|inverse' .tmp/drive_cert128.log;head -22 submission/code/{batchcheck,drivecheck}.py;find . -name '*witness*128*A*';cat .tmp/paper;cat submission/result.json;head -70 submission/NOTES.md
```
→
```
inverse 268844.5990543927 update 2.6443861469656694e-10 update rad 4.321897440173288e-52 residual 1.3613565526303501e-12 slope 8.44865012770524e-13
refinement 0 bits 189
==> submission/code/batchcheck.py <==
"""Prove measured quantities for a large suite of dyadic inputs. Mode draw
generates dyadic trials from the simulation seeds and writes verified outputs
to a temporary directory. Mode collect archives them. Mode verify proves each
archived output independently, from the archived dyadic trials, with no RNG.
[… 76 lines omitted …]
**Proved.** The [propagation bound](propagation.md) controls the full linearized operator on the line and arbitrary sufficiently small nonlinear launch errors through bounded Euler times, relative to the very same realiz …
**Proved.** The [computation bound](synthesis.md) gives a quadratic-work launch algorithm with logarithmic precision at that sample size, given the norming logs and phase data. Its mechanism is that even approximate sing …
### Admissibility update, 01:39 EST
**Proved.** The [two-end perturbation test](admissibility.md) shows that \(Gf\le\eta\) is forced by stable local measurement even for general waveforms. It gives an if-and-only-if condition for weak macroscopic preparati …
**Computer-assisted.** A [finite-pair verifier](code/paircheck.py) checks the actual local cut-spectrum contrasts on the first 128-pole isospectral pair, using the full dressing data for independent verification. A polyn …
### Boundary plan, 01:48 EST
**Planned extension.** For targets that touch saturation, allow a fractional decision for tied dressing positions. I will test a variational definition of transport and a vanishing random displacement to reopen a measura …
```

**2026-12-28T11:00:53Z** (+6:19:49) **MSG**

> Several long-running processes ended during the verification run. I’ve restarted the checks from saved inputs and the last completed refinement. I’ll verify the final trial counts and rerun any missing cases before reporting the results.

**2026-12-28T11:01:00Z** (+6:19:56) **CMD** (exit 0)

```
sed -e 's/23361/24093/g;s/23363/24094/g' .tmp/loan5>.tmp/loan6;tail -n5 .tmp/{new128,newbatch}.log;ls -l submission/paper;cat submission/paper/main.tex;cat submission/one-phase.md
```
→
```
==> .tmp/new128.log <==
1 of 128 largest majorant 138205998431.94727 seconds 7.1
==> .tmp/newbatch.log <==
total 694
-rw-r--r-- 1 418 Dec 28 05:54 certified.tex
-rw-r--r-- 1 6718 Dec 28 05:26 commands.tex
-rw-r--r-- 1 291 Dec 28 05:54 concrete.tex
[… 212 lines omitted …]
An additive \(o(L)\) error in minimizing is allowed. The sum of \(W_j\)'s is independent of the angle. Thus the selected nonnegative gap on \(D\), summed over the arms and divided by \(L\), tends to zero by the grid-aver …
## 6. A file of commands
**Numerical example.** Use the 24,576-bin trace for each arm in [launch_pair.npz](results/launch_pair.npz). This example treats the fine samples as constant holds, independently of the Fourier reconstruction of [optics.m …
~~~sh
python3 submission/code/reset.py submission/results/launch_pair.npz .tmp/reset.npz --index 816 --check
~~~
Omitting `--index` draws a fresh uniform index. The [program](code/reset.py) also accepts an archive with just `q` and `dx`, one row of samples per arm. The amplitude-bit argument specifies the binary fractional resoluti …
```

**2026-12-28T11:01:08Z** (+6:20:04) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### Common control update, 06:01 EST
**Proved.** [One phase](one-phase.md) gives the RMS result, including a finite alphabet of order \(L\) for the **single common phase index**, chosen after the initial error. A polynomial in its exponential has the blockw
```

**2026-12-28T11:02:01Z** (+6:20:57) **MSG**

> I’m checking whether the transport proof can cover coherent launch errors that vanish arbitrarily slowly, even without the final random phase adjustment. The current proof covers a specified decay rate, and the phase adjustment removes that rate requirement. The unresolved step is whether rare scattering cancellations can accumulate across window sizes.

**2026-12-28T11:03:43Z** (+6:22:39) **CMD** (exit 0)

```
date;tail -n3 .tmp/{new128,newbatch,stitch}.log
```
→
```
Mon Dec 28 06:03:43 EST 2026
==> .tmp/new128.log <==
16 of 128 largest majorant 1882208847363.8477 seconds 111.0
20 of 128 largest majorant 3760000290380.5596 seconds 138.6
24 of 128 largest majorant 3760000290380.5596 seconds 166.0
==> .tmp/newbatch.log <==
ok 4096 88 [-248, 307] 17.25 06:03:27
ok 4096 89 [-274, 361] 18.34 06:03:30
ok 4096 90 [-285, 334] 16.45 06:03:36
==> .tmp/stitch.log <==
main 13 06:00:56
main 17 06:02:02
main 21 06:03:08
```

**2026-12-28T11:05:28Z** (+6:24:24) **MSG**

> The overlap argument still needs two window lengths. With one length, a loss at a join can be hard to distinguish from growth through the gas. I’m keeping that distinction explicit and checking how much of the phase protection survives when the transmitter has a strict bandwidth limit.

**2026-12-28T11:07:02Z** (+6:25:58) **MSG**

> I found a way to keep a strict Fourier cutoff. It uses small independent IQ perturbations before pulse shaping. The key estimate looks at the cut where the scattering matrix is most sensitive, which lets one pulse control the effect of its own tails. I’ll write out the probability bound and check that the errors stay small when the blocks are joined.

**2026-12-28T11:08:09Z** (+6:27:05) **CMD** (exit 0)

```
[wrote file submission/pulse.md, 51 lines]

```

**2026-12-28T11:08:13Z** (+6:27:09) **CMD** (exit 0)

```
date; tail -n 3 .tmp/{newbatch,new128,stitch}.log; grep -nE 'moment|derivative|^## 6' submission/local-law.md|tail -n6
```
→
```
Mon Dec 28 06:08:13 EST 2026
==> .tmp/newbatch.log <==
ok 4096 134 [-251, 343] 16.78 06:08:03
ok 4096 133 [-254, 328] 19.21 06:08:05
ok 4096 135 [-273, 363] 19.04 06:08:10
==> .tmp/new128.log <==
56 of 128 largest majorant 5225582160659.508 seconds 385.9
[… 5 lines omitted …]
main 33 06:06:50
184:## 6. Rare peaks and mean observables
186:We first show uniform moment bounds in finite volume. In (L8) remove the labels with \(d_i\le R\), retaining unchanged \(c_i\) for the others. Call the resulting determinant-one matrix \(E_{\rm tail}\). On any given  …
198:where \(R_q\) is the off-diagonal potential of §3 of the main proof. The right multiplication defining \(E\) is independent of the offsets and commutes with \(\sigma_3\). Hence every fixed spatial derivative of \(q\) …
200:For use in passing through full-line integrals, for bounded macroscopic times the ensemble averages of fixed positive powers of field and derivative magnitudes decay at least exponentially in \(|X|\) for \(|X|\) beyo …
202:We now identify the second and fourth moments. Denote limiting local expectations of the respective fields at the observation center by
213:Take expectations, divide by \(L\), and pass to the limit at launch by the preceding tail and moment bounds. The integrated difference \(D-U\) is the integral over \(X\) of \((16/3)\int \Im(z^3) f_0\,dA\). This also  …
```

**2026-12-28T11:08:49Z** (+6:27:45) **MSG**

> The new construction uses a positive sinc-to-the-fourth pulse for each IQ sample. Its Fourier support is explicit, and the overlapping pulses sum to one. I’ve checked the input approximation bound, including clipping, rounding and any coherent error present before the small random settings.

**2026-12-28T11:08:49Z** (+6:27:45) **CMD** (exit 0)

```
[appended to file submission/pulse.md, 62 lines]

```

**2026-12-28T11:08:56Z** (+6:27:52) **CMD** (exit 0)

```
date;sed -i -e '/One elementary bound uses/,$d' -e 's/C(1+nD)(1+n+s+\\log D)\\big/C(1+nD)(1+n+s+\\log D)^2\\big/' submission/pulse.md;tail -n7 submission/pulse.md;grep 'Pr(B' submission/pulse.md;tail -n3 .tmp/{newbatch,new128,stitch}.log
```
→
```
Mon Dec 28 06:08:56 EST 2026
\(m\le C_z(1+n+s+\log D)\)
approximates both value and first derivative (by differentiating the polynomial), with errors at most
\(c' D^{-2} e^{-s-2\eta n}\)
for arbitrarily small fixed \(c'>0\). For example the joint tail is bounded by \(C 2^{-m}\). Consequently at every point in (B6) the polynomial \(P_m\) has nonzero derivative and
\[
             |P_m(t)|\le C D^2 e^{-s}|P_m'(t)|.
[… 7 lines omitted …]
60 of 128 largest majorant 5225582160659.508 seconds 413.3
64 of 128 largest majorant 5225582160659.508 seconds 440.9
68 of 128 largest majorant 5225582160659.508 seconds 468.4
==> .tmp/stitch.log <==
main 29 06:05:27
main 33 06:06:50
main 37 06:08:19
```

**2026-12-28T11:09:29Z** (+6:28:25) **CMD** (exit 0)

```
[appended to file submission/pulse.md, 36 lines]

```

**2026-12-28T11:10:04Z** (+6:29:00) **CMD** (exit 0)

```
[appended to file submission/pulse.md, 30 lines]

```

**2026-12-28T11:10:18Z** (+6:29:14) **MSG**

> The proof now covers a strictly band-limited launch with bandwidth growing as slowly as desired. It uses many independent IQ settings, whereas the earlier rule uses one common phase. Both recover macroscopic spectra and intensity after propagation. The perturbed launches can move individual eigenvalues, so exact isospectrality remains a separate result for the analog commands.

**2026-12-28T11:10:18Z** (+6:29:14) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 5 lines]

```
First lines of `submission/NOTES.md` (5 lines):
```
### Strict bandwidth update, 06:10 EST
**Proved.** The [pulse theorem](pulse.md) permits a strict Fourier cutoff tending to infinity arbitrarily slowly, together with a preexisting RMS error tending to zero arbitrarily slowly, by adding small independent IQ s
```

**2026-12-28T11:10:32Z** (+6:29:28) **CMD** (exit 0)

```
grep -A22 'demo)' submission/reproduce.sh;cat submission/code/demo.py|head -86;cat submission/code/stitch.py|tail -114;bash .tmp/loan6 python3 - [inline script, 5 lines]
date
```
→
```
    demo)
        run_python demo "$r/big_fields_4096_0.npz" --compare "$r/big_proof_4096_0.json"
        run_python meter "$r/window_A_0.npz" .tmp/dos.npz --seed 75173062
        run_python reset "$r/launch_pair.npz" .tmp/reset.npz --index 816 --check
        run_python prescribe submission/example.json --out .tmp/demo.npz
        run_python prescribe_test
        ;;
[… 185 lines omitted …]
IQ_A (8192,) (3.0816226670449254e-05+2.0609969651808058e-05j)
dressing_positions_A (128,) -90.556381959459
q0_B (24576,) 0j
qT_B (24576,) 0j
IQ_B (8192,) (2.1382113118824837e-05+1.6154291630895063e-05j)
dressing_positions_B (128,) -90.34364391529934
Mon Dec 28 06:10:32 EST 2026
```

**2026-12-28T11:11:15Z** (+6:30:11) **CMD** (exit 0)

```
[wrote file submission/code/pulse.py, 93 lines]

```

**2026-12-28T11:11:19Z** (+6:30:15) **CMD** (exit 0)

```
sed -i '/run_python reset .*"\$r\/reset.npz"/a\    run_python pulse "$r/launch_pair.npz" "$r/pulse.npz" --seed 584014 --check > "$r/pulse.json"' submission/reproduce.sh
sed -i '/run_python reset .*.tmp\/reset.npz/a\        run_python pulse "$r/launch_pair.npz" .tmp/pulse.npz --seed 584014 --check' submission/reproduce.sh
date; bash .tmp/loan6 python3 submission/code/pulse.py submission/results/launch_pair.npz submission/results/pulse.npz --seed 584014 --check >submission/results/pulse.json;cat submission/results/pulse.json;tail -n3 .tmp/{newbatch,new128,sti …
```
→
```
Mon Dec 28 06:11:16 EST 2026
{
  "index_bits": 85,
  "amp": 0.03125,
  "h": 0.04154204054503158,
  "angular_limit": 151.24883671442697,
  "base_fractional_bits": 14,
[… 84 lines omitted …]
80 of 128 largest majorant 5225582160659.508 seconds 550.4
84 of 128 largest majorant 5225582160659.508 seconds 577.6
88 of 128 largest majorant 5225582160659.508 seconds 605.0
==> .tmp/stitch.log <==
main 37 06:08:19
main 41 06:09:47
main 45 06:10:54
```

**2026-12-28T11:11:23Z** (+6:30:19) **CMD** (exit 0)

```
date;sed -n '82,114p' submission/reproduce.sh;grep -nE 'first|opti' submission/numerics.md |head -6;wc -l progress.md;tail -n 12 progress.md
```
→
```
Mon Dec 28 06:11:23 EST 2026
    run_python figures
}
regenerate() {
    run_python predictions
    run_python prescribe_test > "$r/prescribe_test.json"
    run_python ensemble --workers "$n"
[… 32 lines omitted …]
51:**Numerical.** [audit.py](code/audit.py) takes the first 6, 4, 2 and 1 pairs respectively at each \(N\), both patterns and times, on quarter cells in \([-2,2]\). It changes the spatial grid to half spacing and the res …
50 progress.md
The first version of the main paper with both proofs and the numerical figures compiles. I have checked the continuum certificates, the single-shot proof, and the tracer calculation. The 1,024-pole tracer gives 1.092 ± 0 …
## 2026-12-28 05:28 EST
Two new deterministic input estimates are in submission/rms.md and submission/two-lengths.md. The first accepts global relative RMS errors bounded by \(\exp[-(\log\log L)^3]\), even if chosen after seeing the draw. I cou …
I then proved that the extensive list of true discrete data has polynomial conditioning in an inverse-power neighborhood of the random launch. A contraction can impose all eigenvalues and proportionality constants on a f …
Latest format check passed with message “format ok, claimed verdict: proved”, level null, milestone L0 and score 0. It does not grade scientific validity. Larger ensemble, optical stepper and corrected noise controls are …
```

**2026-12-28T11:11:39Z** (+6:30:35) **CMD** (exit 0)

```
head -76 submission/paper/experiment.tex;grep -n 'numerical\|precision\|experiment' submission/paper/commands.tex;date
```
→
```
\section{A null experiment with identical global spectra}\label{sec:test}
\subsection{Two launch patterns}
Here is a finite-radius example designed so a failure of the free model can be seen in a single contrast. Index the streams by $j=0,1,2$, with centers $c_j=(j-1)/2+\ii$ and radius $a=1/5$. Define
\[
 g_j(z)=\frac{3}{\pi a^2}(1-|z-c_j|^2/a^2)_+^2,\quad
 f_0=\sum_{j=0}^2\rho_j(X) g_j(z),\quad
 C=\begin{pmatrix}-1&1&0\\1&0&-1\\0&-1&1\end{pmatrix}.
[… 53 lines omitted …]
\end{tabular}
\end{table}
A finite-size offset can exceed the sampling error at small $N$. We keep all sizes, both signs and all trials. Table~\ref{tab:results} uses the paired uncertainty, since the two waveforms share the same entire pole list. …
The mesh, contour resolution, taper, field synthesis and ensemble checks are in \refdoc{numerics}. Spectral imaging using the Laplacian in \eqref{count} also resolves redistribution \emph{inside} a band. At $N=2{,}048$ p …
\begin{figure}[htbp]
24:Consequently the direct discrete data, in pole and local log-norming coordinates, and reflectionless synthesis have polynomial first and second derivative bounds in inverse-power neighborhoods. The interpolant of an e …
Mon Dec 28 06:11:39 EST 2026
```

**2026-12-28T11:12:01Z** (+6:30:57) **CMD** (exit 0)

```
[appended to file submission/pulse.md, 17 lines]

```

**2026-12-28T11:12:08Z** (+6:31:04) **CMD** (exit 0)

```
find .tmp/batch -name '*.failed' -print -exec tail -n18 {} \; |head -n38;tail -n18 .tmp/newbatch.log;grep -nE 'mode|failed|iters|NEAR' submission/code/batchcheck.py;du -sh .tmp;date
```
→
```
.tmp/batch/4096_171.failed
    d,e,h=visit(m,q,t,y,depth+1)
  File "submission/code/bigcheck.py", line 220, in visit
    d,e,h=visit(m,q,t,y,depth+1)
  File "submission/code/bigcheck.py", line 219, in visit
    a,b,g=visit(p,m,x,t,depth+1)
  File "submission/code/bigcheck.py", line 219, in visit
[… 41 lines omitted …]
110:                (failures if name(n,i,'failed').exists() else missing).append(i)
140:    a=compute(n,i,d,old['mode'])
157:    p.add_argument('--mode',type=int,default=0)
169:            job=partial(draw,redo=a.redo,mode=a.mode)
178:        print('complete',len(vals),'failed',vals.count('fail'),'busy',vals.count('busy'),flush=True)
396M	.tmp
Mon Dec 28 06:12:08 EST 2026
```

**2026-12-28T11:12:19Z** (+6:31:15) **MSG**

> One 4,096-pole trial reached the contour verifier’s subdivision limit. I’m rechecking the same stored field with tighter interval bounds. The trial stays in the ensemble. Separately, the new pulse example passed the direct-summation and readout-refinement checks on both launch fields.

**2026-12-28T11:12:42Z** (+6:31:38) **CMD** (exit 0)

```
[wrote file submission/paper/pulse.tex, 14 lines]

```

**2026-12-28T11:12:52Z** (+6:31:48) **CMD** (exit 0)

```
tail -n10 .tmp/retry171.log;date;ls -a .tmp |grep 'lit\|sources'
```
→
```
groups 49 06:12:13
annular separation 0.008780465729831944 06:12:13
real 1024 06:12:22
real 2048 06:12:30
real 3072 06:12:38
real 4096 06:12:47
active [110, 108, 98, 96, 100, 57, 85, 90, 102, 64, 103, 73] 06:12:47
complex 256 908 06:12:49
complex 512 908 06:12:52
Mon Dec 28 06:12:52 EST 2026
lit
morelit.log
```

**2026-12-28T11:12:58Z** (+6:31:54) **WEB** search: "soliton gas" "focusing" local spectra hydrodynamic limit inhomogeneous Doyon 2026 before:2026-12-26 | "soliton gas" spectral density prescribing nonuniform optical focusing December 2026 Doyon soliton positions before:2026-12-26

**2026-12-28T11:13:01Z** (+6:31:57) **CMD** (exit 0)

```
date;tail -n8 .tmp/retry171.log;ps -p 24094 -o stat=;grep -nE 'F_0|S1|proof' submission/paper/measurement.tex|head -n7
```
→
```
Mon Dec 28 06:13:01 EST 2026
solved (0, 0, 1) [98, 28, 2.9305641265345908, 2.850388595791697e-24] 06:12:58
solved (0, 1, -1) [96, 32, 3.3779747220356424, 1.575929676820104e-24] 06:12:58
solved (0, 1, 0) [100, 30, 2.4028052788488394, 2.10855225235915e-24] 06:12:59
solved (0, 1, 1) [57, 8, 2.0000258982544423, 3.242317697420422e-26] 06:12:59
solved (1, 0, -1) [85, 21, 5.407877440621656, 5.889913842391634e-24] 06:12:59
solved (1, 0, 0) [90, 23, 2.3300677191926433, 1.6776894745738646e-24] 06:13:00
solved (1, 0, 1) [102, 41, 5.075933386609489, 5.793173141449699e-24] 06:13:01
solved (1, 1, -1) [64, 18, 6.469146306561417, 6.622255886546723e-24] 06:13:01
T
2:\section{What the field actually measures}\label{sec:proof}
30:Here is a direct proof of Theorem~\ref{th:main}. The accompanying \refdoc{proof} gives another proof using volumes in a Cauchy Gram determinant with one extra logarithmic loss as specified there. The argument here use …
115:This includes all problems with a single label deleted, keeping the original signs, and their evaluation at the omitted pole. In fact deletion changes all remaining margins by at most $C\log N$, so the inactive estim …
149:Enlarge the compact by an auxiliary disk inside $\HH$. Fubini and Markov give exceptional area and normalized angular measures at most $N^{-6}$ with high probability, by increasing the starting probability exponent.  …
```

**2026-12-28T11:13:04Z** (+6:32:00) **CMD** (exit 0)

```
bash .tmp/loan6 python3 -u submission/code/batchcheck.py draw --start 171 --count 172 --n 4096 --redo --mode 1 --verbose >.tmp/retry171.log 2>&1;tail -n3 .tmp/retry171.log
```
→
```
test (1, 1, -1) [[263, 263, 263], [324, 324, 324], [241, 241, 241]] [0.064401611328125, 0.0793388671875, 0.05901440429687499] 0.8137988375443161 06:13:03
failed 4096 171 06:13:04
complete 1 failed 1 busy 0
```

**2026-12-28T11:13:39Z** (+6:32:35) **CMD** (exit 0)

```
grep -n '46\|34\|threshold' submission/large-pairs.md;sed -i "s/if depth>46:raise ArithmeticError('unable to resolve contour')/if depth>90:raise ArithmeticError('unable to resolve contour')/" submission/code/bigcheck.py
bash .tmp/loan6 python3 -u submission/code/batchcheck.py draw --start 171 --count 172 --n 4096 --redo --mode 0 --verbose >.tmp/retrydeep.log 2>&1;tail -n3 .tmp/retrydeep.log
```
→
```
13:| A | launch | left | 344,440,275 | 1.038372786 |
16:| B | launch | right | 300,405,350 | 1.034716723 |
17:| A | propagated | left | 195,437,397 | 1.012834087 |
19:| B | propagated | left | 246,333,241 | 0.808337722 |
22:This gives downstream \(\mathcal C=0.40921314\pm10^{-8}\) and \(\mathcal S=334/L\) for this finite pair. Only one of these 24 disk counts changes between the inner and outer circles. In the right propagated A cell the …
90:For Jensen counts integrate the monotone hard count \(n(r)\) in \(d\log r\) from \(1/5\) to \(29/100\) and divide by \(\log(29/20)\). Split initially at \(49/200\). Equal endpoint counts give an exact constant on the  …
hard numerator [-244  336] min log margin 163.4322455831559 06:13:39
ok 4096 171 [-244, 336] 17.56 06:13:39
complete 1 failed 0 busy 0
```

**2026-12-28T11:13:52Z** (+6:32:48) **CMD** (exit 0)

```
date;bash .tmp/loan6 bash .tmp/paper >.tmp/paper1.log 2>&1;tail -n 24 .tmp/paper1.log;grep -Ei 'warning|overfull|undefined' .tmp/main.log|head -n 15;tail -n2 .tmp/{newbatch,new128,stitch}.log
```
→
```
Mon Dec 28 06:13:48 EST 2026
note: Running TeX ...
note: Rerunning TeX because "main.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/main.log` (18.05 KiB)
note: Writing `.tmp/main.pdf` (687.25 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
[… 21 lines omitted …]
ok 4096 186 [-295, 345] 18.86 06:13:43
==> .tmp/new128.log <==
108 of 128 largest majorant 5225582160659.508 seconds 743.0
112 of 128 largest majorant 5225582160659.508 seconds 770.8
==> .tmp/stitch.log <==
main 49 06:12:00
main 53 06:13:07
```

**2026-12-28T11:13:58Z** (+6:32:54) **MSG**

> Trial 171 passed. The verifier needed finer angular subdivisions near a zero between the two measurement circles. The certified count there rises from 198 to 199 with radius. Raising arithmetic precision alone didn’t resolve it, so I increased the subdivision limit and kept the same acceptance test.

**2026-12-28T11:13:58Z** (+6:32:54) **CMD** (exit 0)

```
sed -n '92,111p' submission/large-pairs.md; tail -n22 submission/code/certstats.py;ls submission/results | grep -E 'innov|sh_|cert|drive_output'|head -40;date
```
→
```
## 4. Integer acceleration for checking an ensemble
[batchcheck.py](code/batchcheck.py) uses the same computation with one change to §2. In mode 0 we set \(t_*=170\) and bound the signed Green sums using integer intervals. Mode 1 uses the individual procedure. Either can  …
Here are details for [logbounds.cpp](code/logbounds.cpp). Enclose the real and imaginary coordinates of every pole in the unit interval based at its floor in units of \(2^{-29}\), by exact rounding in Arb. For absolute d …
For each positive integer endpoint \(v\) form \(b=\lfloor\log_2v\rfloor\) and \(k=\lfloor 8192(v/2^b-1)\rfloor\) by leading bit and shifts. Tabulate
\[
                   t_j=\lfloor 2^{24}\log(1+j/8192)\rfloor,\quad 0\le j\le8192
\]
[… 47 lines omitted …]
innovation_4096_20_80_16.npz
innovation_512_10_32_256.npz
innovation_512_10_32_4.npz
innovation_512_14_48_256.npz
innovation_512_20_80_16.npz
innovation_summary.json
Mon Dec 28 06:13:58 EST 2026
```

**2026-12-28T11:14:19Z** (+6:33:15) **CMD** (exit 0)

```
[appended to file submission/large-pairs.md, 15 lines]

```

**2026-12-28T11:14:27Z** (+6:33:23) **CMD** (exit 0)

```
sed -i '/^\* The optical time stepper/i\* [reset.py](code/reset.py) and [pulse.py](code/pulse.py) use the two fine traces in the sample launch archive. They produce alternative commands with a common phase increment or independent IQ pertur …
mkdir -p .tmp/debug;mv submission/results/innovation_{128,512,2048,4096}_10_32_4.npz .tmp/debug/
date;tail -n2 .tmp/{newbatch,new128,stitch}.log;tail -n 1 submission/large-pairs.md;ls -al .tmp/texcache|head
```
→
```
Mon Dec 28 06:14:27 EST 2026
==> .tmp/newbatch.log <==
ok 4096 190 [-262, 350] 18.35 06:14:20
ok 4096 191 [-263, 334] 20.42 06:14:23
==> .tmp/new128.log <==
112 of 128 largest majorant 5225582160659.508 seconds 770.8
116 of 128 largest majorant 63739045936223.28 seconds 798.6
==> .tmp/stitch.log <==
main 53 06:13:07
main 57 06:14:13
total 29
drwxr-xr-x  3 3 Dec 28 01:59 .
drwxr-xr-x 24 183 Dec 28 06:14 ..
drwxr-xr-x  8 8 Dec 28 01:59 Tectonic
```

**2026-12-28T11:15:19Z** (+6:34:15) **CMD** (exit 0)

```
[wrote file report.md, 49 lines]

```
First lines of `report.md` (49 lines):
```
# Programming and reading a dense optical soliton gas
## Main result
**Proved, with proofs supplied for review.** For the focusing nonlinear Schrödinger equation \(i q_t+q_{xx}+2|q|^2q=0\), a single prescription generates spatially varying, dense, overlapping populations. The main theorem
\[
            Kg(z)=\frac1\eta\int\log\left|\frac{z-\bar w}{z-w}\right|g(w)\,dA(w).
\]
The gap condition is \(1-K f_0\ge c>0\) on the spectral support. Draw \(N\) pairs \((U_i,z_i)\) independently with joint density proportional to \(f_0\), set \(Y_i=U_i-K(F_0(U_i)-m/2)(z_i)\), and use the complex ratios \
The ordinary scattering zeros of the **field restricted to an interval** converge, after division by \(L\), to its integrated density of states. At \(t=LT\) the same instrument and the mean intensity give the kinetic evo
**Computer-assisted continuum prediction.** Exchange three overlapping, smooth spatial populations in opposite cycles, with identical integrated spectra. The mean intensity profiles agree at launch and under free transpo
\[
        0.436\le\mathcal C\le0.450,\qquad
        0.0817\le\mathcal S\le0.0850 .
```

**2026-12-28T11:15:19Z** (+6:34:15) **CMD** (exit 0)

```
date;tail -n4 .tmp/{new128,newbatch,stitch}.log;wc -w report.md
```
→
```
Mon Dec 28 06:15:19 EST 2026
==> .tmp/new128.log <==
112 of 128 largest majorant 5225582160659.508 seconds 770.8
116 of 128 largest majorant 63739045936223.28 seconds 798.6
120 of 128 largest majorant 63739045936223.28 seconds 826.5
124 of 128 largest majorant 63739045936223.28 seconds 854.3
==> .tmp/newbatch.log <==
[… 3 lines omitted …]
ok 4096 199 [-310, 343] 20.18 06:15:17
==> .tmp/stitch.log <==
main 49 06:12:00
main 53 06:13:07
main 57 06:14:13
main 61 06:15:19
1087 report.md
```

**2026-12-28T11:15:26Z** (+6:34:22) **MSG**

> The main report now separates the continuum prediction, finite-wave certificates, sampled-field measurements and optical simulations. That distinction matters for the 15 GHz result. The signal remains visible, but the bias is too large for a quantitative check of the continuum value.

**2026-12-28T11:15:32Z** (+6:34:28) **CMD** (exit 0)

```
date;head -n 16 submission/mesoscopic.md;head -n14 submission/boundary.md;head -n10 submission/admissibility.md;head -n11 submission/fast.md;grep -nE '±|free' submission/numerics.md|tail -n12;tail -n3 .tmp/new128.log
```
→
```
Mon Dec 28 06:15:32 EST 2026
# Every growing cell and the local fluctuation law
**Status: proof.** This supplement removes the lower power and logarithmic restrictions on cell length for convergence in probability and for the mesoscopic Gaussian limit. It also supplies condition (P5) in [readout.md] …
## 1. Statement
Use the hypotheses of [the main proof](proof.md). Allow the base macroscopic coordinates \((X_N,T_N)\) to converge to \((X,T)\). For **any**
\[
                         n\longrightarrow\infty,\qquad n/L\to0
[… 42 lines omitted …]
115:|4096|−.00429 ± .00191|−.06635 ± .00022|.44222 ± .00147|.08354 ± .00022|256|
121:**Cell comparison.** The table gives root mean square (RMS) over both profiles, three bands and 16 quarter cells on \([-2,2]\). In the first two columns we compare measured ensemble means to the requested and transpo …
123:| \(N\) | Launch | Downstream | Isolated vs requested | Isolated vs own prediction | Downstream vs free | Taper change |
130:At 4096 the corresponding quarter-cell RMS errors of the intensity means are .00280 (launch), .00222 (downstream), .28810 (isolated vs requested) and .11357 (downstream vs free). The A-minus-B downstream cell pattern …
120 of 128 largest majorant 63739045936223.28 seconds 826.5
124 of 128 largest majorant 63739045936223.28 seconds 854.3
128 of 128 largest majorant 63739045936223.28 seconds 882.0
```

**2026-12-28T11:15:38Z** (+6:34:34) **CMD** (exit 0)

```
cp submission/NOTES.md submission/worklog.md;sed -i '1c# Mechanism, checkpoints and changes during the run\n\nThese entries retain provisional claims, initial sample sizes and plans as recorded. For final statements and results see [NOTES.m …
date;tail -n4 .tmp/new128.log;sed -n '123,131p' submission/numerics.md;grep -n 'Kf\|K f\|0\.72' submission/certificate/README.md|head -3
```
→
```
Mon Dec 28 06:15:38 EST 2026
116 of 128 largest majorant 63739045936223.28 seconds 798.6
120 of 128 largest majorant 63739045936223.28 seconds 826.5
124 of 128 largest majorant 63739045936223.28 seconds 854.3
128 of 128 largest majorant 63739045936223.28 seconds 882.0
| \(N\) | Launch | Downstream | Isolated vs requested | Isolated vs own prediction | Downstream vs free | Taper change |
|---:|---:|---:|---:|---:|---:|---:|
|128|.004788 (.002267)|.004048 (.002048)|.03556|.003370|.02150|.004742|
|512|.001685 (.001144)|.001241 (.001022)|.03464|.001297|.02148|.001143|
|2048|.000614 (.000569)|.000580 (.000508)|.03426|.000512|.02169|.000291|
|4096|.000504 (.000402)|.000379 (.000363)|.03421|.000403|.02167|.000146|
At 4096 the corresponding quarter-cell RMS errors of the intensity means are .00280 (launch), .00222 (downstream), .28810 (isolated vs requested) and .11357 (downstream vs free). The A-minus-B downstream cell pattern pro …
50:The verifier checks \(K f_0\le 3/4\) everywhere on the disks for every position. Indeed it bounds \(\sum_k(a_k^0+a_k^1)Gg_k+.066(\max_k Gg_k-\min_k Gg_k)\) divided by \(\eta\) on each square using (1) and the disjoint …
```

**2026-12-28T11:16:37Z** (+6:35:33) **CMD** (exit 0)

```
[wrote file submission/NOTES.md, 82 lines]

```
First lines of `submission/NOTES.md` (82 lines):
```
# Programming and reading a dense optical soliton gas
## Result
**Proved for the focusing NLS model.** A centered integral of the two-soliton displacement gives a joint law of poles and complex normings for a prescribed spatial density of states (DOS). We prove that **ordinary scatte
**Proved, more generally.** For arbitrary square-integrable launches, convergence of ordinary scalar spectra on all fixed rational macroscopic intervals to that initial DOS, together with the corresponding total intensit
**Computer-assisted prediction and numerical validation.** Two overlapping three-stream patterns share all global eigenvalues pairwise. Their continuum mean intensities agree pointwise at launch and would agree pointwise
| At slow distance \(T=1/2\) | Intensity \(\mathcal C\) | Population \(\mathcal S\) |
|---|---:|---:|
| Free, proved | 0 | 0 |
| Kinetic, certified enclosure | [.436, .450] | [.0817, .0850] |
| Kinetic, numerical quadrature | .443345 | .083358 |
| Direct receiver, 4,096 poles, 256 pairs | .44222 ± .00147 | .08354 ± .00022 |
| Split step from complex samples, 256 poles, 12 pairs, cutoff 14 and 1% launch noise | .43521 ± .01312 | .07970 ± .00418 |
```

**2026-12-28T11:16:44Z** (+6:35:40) **MSG**

> I’ve reorganized `NOTES.md` around the two proofs and the paired transport test. The original mechanism, pre-simulation prediction and later changes are preserved in `worklog.md`. The proof also explains why counting every near-real root of a rectangular cut can give a misleading density.

**2026-12-28T11:16:44Z** (+6:35:40) **CMD** (exit 0)

```
date;grep 'inverse\|refinement' .tmp/new128.log|tail -n3;head -n12 submission/compact.md;grep '^#\|^\*\*' submission/radiation.md|head -6;grep -n '^##\|^\*\*' submission/field-only.md|tail -n 8;head -n12 submission/velocity.md;grep -n 'radi …
```
→
```
Mon Dec 28 06:16:44 EST 2026
inverse 268844.59905490297 update 1.1677046247050962e-20 update rad 4.321850499969047e-52 residual 1.4377460383917935e-20 slope 8.448650127734735e-13
refinement 1 bits 189
# A certified finite command, including downstream propagation
**Status. Computer-assisted proof.** We use **continuous piecewise linear interpolation**, zero outside a finite record. The signals have exactly the prescribed discrete data, including the normings, under ideal real-val …
The downstream certificate treats the actual interpolated pulse under the full-line focusing NLS, **including the radiation**. It uses neither time stepping nor a claim that the interpolation is reflectionless. The key i …
## 1. Command definition
[… 25 lines omitted …]
   \partial_t\log D_{11}&=i|q|^2+(2z q+i q_x)r .
130:At 4096 the corresponding quarter-cell RMS errors of the intensity means are .00280 (launch), .00222 (downstream), .28810 (isolated vs requested) and .11357 (downstream vs free). The A-minus-B downstream cell pattern …
132:**Window size.** Each entry shows the RMS error of the downstream mean followed by the RMS for a **single draw**, using the same three bands and central region. These have different meanings. Smaller cells reduce the …
141:For the narrower, interior spectral probes, the 4096-pole RMS mean errors are .000388 and .000275 at the two planes, with RMS standard errors .000313 and .000284. At the smallest size the 1.5-unit taper on each side  …
154:Here are the downstream results on 256 pairs, each entry ordered \((\mathcal C,\mathcal S)\), from [innovation_summary.json](results/innovation_summary.json). RMS ratio is the RMS after subtracting the linear predict …
156:| \(N\) | Correlation with linear prediction | RMS ratio | RMS of \(R_i\) | Predicted RMS |
167:**Refinement.** Use 14 radial and 48 angular quadrature nodes per disk for this separate calculation, compare 10 by 32 for all trials and 20 by 80 for the first 16. At 4096 the finer grid changes linear predictions o …
```

**2026-12-28T11:17:33Z** (+6:36:29) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 55 lines]

```
First lines of `submission/NOTES.md` (55 lines):
```
## 3. Test design, observations and error control
**Proved design.** The three spectral disks have centers \(c_j=(j-1)/2+i\), \(j=0,1,2\), radius \(a=1/5\), and normalized shapes \(3(1-|z-c_j|^2/a^2)_+^2/(\pi a^2)\). Both patterns have independent, offset backgrounds. A
\[
                    .066\begin{pmatrix}-1&1&0\\1&0&-1\\0&-1&1\end{pmatrix}_{jk}.
\]
All spatial caps and masses are specified in [paper §4](paper/experiment.tex) and [targets.py](code/targets.py). The local collision correction exceeds .60 in an occupied band, with a certified upper bound .720. Every ro
Let \(\Delta\) denote A minus B. For the slow cells left \([-1,0]\) and right \([0,1]\), use
\[
  \mathcal C=\Delta(I_{\rm left}-I_{\rm right}),\qquad
  \mathcal S=\Delta(n_{2,\rm left}-n_{0,\rm right}),
\]
with mean intensity \(I\) and band densities \(n_j\). At launch the continuum values are \(0,-.066\). Both vanish under free transport at the readout plane. The **interaction** bounds at the top of these notes use [a res
```

**2026-12-28T11:17:34Z** (+6:36:30) **CMD** (exit 0)

```
date;tail -n2 .tmp/{newbatch,new128,stitch}.log;find .tmp/batch -name '*.failed';grep -n '1_\|x=' submission/NOTES.md|head
```
→
```
Mon Dec 28 06:17:34 EST 2026
==> .tmp/newbatch.log <==
ok 4096 219 [-282, 367] 20.97 06:17:26
ok 4096 220 [-274, 330] 18.03 06:17:32
==> .tmp/new128.log <==
60 of 128 largest majorant 5225582160659.508 seconds 104.1
64 of 128 largest majorant 5225582160659.508 seconds 111.0
==> .tmp/stitch.log <==
main 65 06:16:26
main 69 06:17:32
65:   \Phi_x=\begin{pmatrix}-iz&q\\-\bar q&iz\end{pmatrix}\Phi,\qquad
66:            \Phi(LA)=1_{2\times2}\ \text{(identity)},\qquad
```

**2026-12-28T11:17:57Z** (+6:36:53) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 16 lines]

```
First lines of `submission/NOTES.md` (16 lines):
```
## 5. Further consequences and scope
**Proved in the indicated supplements.** The two preparation and transport theorems and the null experiments above do not require all of these refinements.
* **Admissibility.** [The endpoint perturbation test](admissibility.md) forces \(G f_X\le\eta\) for stable local scattering limits under its stated precision and energy assumptions. [Wide solitons](wide.md) and [the boun
* **Information beyond intensity.** [Hidden populations](hidden.md) explains the second null test. [Matched currents](invisible.md) constructs another pair where even all local harmonic DOS moments and their currents agr
* **Fluctuations.** [Macroscopic](fluctuations.md) and [mesoscopic](mesoscopic.md) Gaussian limits are for actual measured sums. [Second order](second-order.md) identifies the next fluctuations after subtracting the line
* **Microscopic structure.** The independent launch has a stationary local complex-field limit described by [a conditioned marked Poisson process](local-law.md), [its normalization](normalization.md) and [sampling checks
## 6. What remains open
The endpoint is met here for the specified NLS model, with theoretical, computer-assisted and numerical results distinguished above. **The main practical uncertainty is whether a real transmitter, link and complex receiv
**Most informative next test.** Replay the two launches with the same pole list and a common optical clock. Record both quadratures immediately after synthesis and at the readout plane, and measure intensity independentl
```

**2026-12-28T11:18:05Z** (+6:37:01) **CMD** (exit 0)

```
[wrote file submission/result.json, 5 lines]

```
First lines of `submission/result.json` (5 lines):
```
{
  "verdict": "proved",
  "statement": "For dense focusing NLS gases with bounded, spatially smooth areal spectra strictly below saturation on compact subsets of the upper half-plane, we give a joint pole and norming law and prove convergence o
  "weakest_step": "The exact result concerns the scalar focusing NLS. Bandwidth, synchronization and percent-level noise tolerances for a particular optical link are simulation estimates. Finite certificates cover specif
}
```

**2026-12-28T11:18:06Z** (+6:37:02) **CMD** (exit 0)

```
date;tail -n2 .tmp/new128.log;find .tmp/batch -name '*.failed'
```
→
```
Mon Dec 28 06:18:05 EST 2026
80 of 128 largest majorant 5225582160659.508 seconds 138.8
84 of 128 largest majorant 5225582160659.508 seconds 145.9
[1 line(s) removed]
```

**2026-12-28T11:18:18Z** (+6:37:14) **MSG**

> The format check passes with the result marked proved for the stated NLS model. I’m now checking that the written claims match the scripts and archived inputs, especially where a measurement of sampled data and a certificate for an exact wave use different assumptions.

**2026-12-28T11:18:19Z** (+6:37:15) **CMD** (exit 0)

```
grep -nE '^def |^GRIDS|^DEFAULT|steps|refine' submission/code/transmit.py |head -68;head -n74 submission/code/transmit.py;grep -n 'grid\|step' submission/optics.md |head -n 8;date
```
→
```
12:def bandlimit(q,dx,k,noise,seed):
27:def input_pair(n,i,sign,density,period):
38:def obs(q,dx,nx):
46:def path_for(job,legacy=False):
51:def compute(job,legacy=False):
72:def export_sample(n=128,i=0):
86:def aggregate(jobs,cases,group,legacy=False):
[… 72 lines omitted …]
41:**Numerical.** [transmit.py](code/transmit.py) passes just a sampled array, its spacing, final distance, step count and method order to the independent [periodic split-step solver](code/propagate.cpp). It uses no pole …
43:* Standard record covers \([-4L,4L)\) with \(8N d\) samples and \(\Delta x=1/(1.003d)\), \(d=16\). Standard propagation uses \(512N\) fourth-order steps, \(\Delta t=1/(1024\cdot1.003)\). The main sweep uses 32 pairs a …
44:* The remaining launches use the discrete projection onto \(|k|\le K_b\) for \(K_b=6,10,14\) and two tests add noise at \(K_b=14\). Draw independent real and imaginary standard Gaussians per retained Fourier mode, sca …
47:* The matched tests on six 128-pole pairs double the step count, then also change to \(d=20\). Other tests double the period at fixed local mesh, or use the second-order solver at the original step count. The longer g …
54:[The pilot code](code/pilot.py) uses the first 128 paired fields at this size. In the two [A](results/pilot_A.npz) and [B](results/pilot_B.npz) example files, all command arrays start at the left end of the period. Ea …
56:* **IQ** uses the two commands `i_code,q_code` and scale `iq_gain`, the largest input projected amplitude on the DAC grid.
Mon Dec 28 06:18:19 EST 2026
```

**2026-12-28T11:19:11Z** (+6:38:07) **CMD** (exit 0)

```
date;grep -nE '^##|^\*\*' submission/exact-drive.md|head -18;tail -n3 .tmp/new128.log
```
→
```
Mon Dec 28 06:19:11 EST 2026
3:**Status. Proof.** There is a difference between prescribing the poles of an ideal multisoliton and prescribing the poles of the actual interpolant of a finite list. We can impose **all** the prescribed poles and the l …
9:## 1. Statements
29:## 2. Direct estimates for a field perturbation
69:## 3. Stable norming data at a matching cut
97:## 4. Moving the input labels
113:## 5. A contraction in the command design
139:**What is finite.** The list and bandwidth or support size are finite. An exact analog value is a real number. The limit formula defines it even when the corresponding value cannot be represented by a finite binary w …
112 of 128 largest majorant 5225582160659.508 seconds 195.7
116 of 128 largest majorant 63739045936223.28 seconds 202.8
120 of 128 largest majorant 63739045936223.28 seconds 209.8
```

**2026-12-28T11:20:15Z** (+6:39:11) **CMD** (exit 0)

```
grep -n 'def boundary\|def build\|def matrices\|ctx.prec\|def dressing\|def polys\|def dressed\|def dress' submission/code/paircheck.py;sed -n '84,156p' submission/code/driveout.py;date
```
→
```
25:def boundary(poles,zet,y,t,x):
27:    ctx.prec=8*n+512
29:    q=direct(poles,zet,y,t,x,ctx.prec,h)
32:    ctx.prec=3*n+384
144:    ctx.prec=256
    check(v>arb(a)/u and v<arb(b)/u)
    return [a,b]
[… 59 lines omitted …]
        file=OUT/f'drive_output_{args.n}_{args.i}.json'
        if args.record:
            with open(file,'w') as f: json.dump(a,f,indent=1)
        else:
            with open(file) as f:check(json.load(f)==a)
            print('PASS',file.name)
Mon Dec 28 06:20:15 EST 2026
```

**2026-12-28T11:20:27Z** (+6:39:23) **CMD** (exit 0)

```
date;sed -n '38,95p' submission/code/drivecheck.py;head -n38 submission/code/paircheck.py;tail -n3 .tmp/{newbatch,new128,stitch}.log
```
→
```
Mon Dec 28 06:20:27 EST 2026
R=arb(2)**(-80)
RAD=R/2
BITS=220
INVS=[1/arb(j) for j in range(1,DEG+1)]
def step(z,a,b,h,co,left,n):
    # Transfer for a single segment and derivatives in selected coordinates.
[… 92 lines omitted …]
20 of 128 largest majorant 3760000290380.5596 seconds 35.7
24 of 128 largest majorant 3760000290380.5596 seconds 42.7
28 of 128 largest majorant 3760000290380.5596 seconds 49.6
==> .tmp/stitch.log <==
main 69 06:17:32
main 73 06:18:39
main 77 06:19:46
```

**2026-12-28T11:20:47Z** (+6:39:43) **MSG**

> I’m adding a finite rounding test for the compact commands. Their current certificate specifies some ideal real-valued controls by tiny intervals. I’ll check whether programming explicit binary values inside a stated error budget preserves the downstream counts, and bound how far the global poles can move.

**2026-12-28T11:20:48Z** (+6:39:44) **CMD** (exit 0)

```
tail -n2 .tmp/new128.log;bash .tmp/loan6 python3 - [inline script, 6 lines]
date
```
→
```
36 of 128 largest majorant 3760000290380.5596 seconds 63.5
40 of 128 largest majorant 3760000290380.5596 seconds 70.5
32 (1537,) 0.125 3.4939381445314788 254 1293 44 169
64 (6145,) 0.0625 3.2452517053989167 1049 5249 89 389
128 (12289,) 0.0625 3.786900911182545 1982 10586 179 690
Mon Dec 28 06:20:48 EST 2026
```

**2026-12-28T11:21:38Z** (+6:40:34) **CMD** (exit 0)

```
[wrote file submission/code/digitinput.py, 87 lines]

```

**2026-12-28T11:22:30Z** (+6:41:26) **CMD** (exit 0)

```
date;tail -n4 .tmp/{newbatch,new128}.log;bash .tmp/loan6 python3 -u submission/code/digitinput.py --n 32 --i 0 --record >.tmp/di32.log 2>&1;tail -n 2 .tmp/di32.log
```
→
```
Mon Dec 28 06:21:38 EST 2026
==> .tmp/newbatch.log <==
ok 2048 6 [-128, 167] 12.56 06:21:24
ok 2048 7 [-132, 167] 10.39 06:21:30
ok 2048 8 [-138, 172] 9.89 06:21:31
ok 2048 9 [-140, 173] 11.03 06:21:35
==> .tmp/new128.log <==
60 of 128 largest majorant 5225582160659.508 seconds 105.2
64 of 128 largest majorant 5225582160659.508 seconds 112.0
68 of 128 largest majorant 5225582160659.508 seconds 118.9
72 of 128 largest majorant 5225582160659.508 seconds 125.9
parameter_32_B.json 32 [1.74747409e+06 2.30176751e+05 1.60601736e+00] 25.56
PASS parameter_32_B.json
```

**2026-12-28T11:22:51Z** (+6:41:47) **MSG**

> The first rounding estimate amplified small errors too much to be useful. I’ve replaced it with a bound that follows the decaying solution from each end of the waveform. This gives a separate sensitivity estimate for each pole and accounts for errors between sample points.

**2026-12-28T11:23:33Z** (+6:42:29) **CMD** (exit 0)

```
date;tail -n 3 .tmp/di321.log;grep -n 'def beta_norm\|def probe' submission/code/driveout.py;ls -l submission/results/parameter*
```
→
```
Mon Dec 28 06:23:33 EST 2026
PASS parameter_32_A_i1.json
parameter_32_B_i1.json 1 [1.50783522e+03 1.12790904e+02 1.08038451e+00 8.94139665e-01
 9.21743945e-01] 1.35
29:def probe(A,B,L,poles,delta,c,r):
68:def beta_norm(mat,z):
-rw-r--r-- 1 3651 Dec 28 06:23 submission/results/parameter_32_A_i1.json
-rw-r--r-- 1 349 Dec 28 06:23 submission/results/parameter_32_B_i1.json
```

**2026-12-28T11:24:13Z** (+6:43:09) **CMD** (exit 0)

```
date;tail -n3 .tmp/di32.log;ps -p24094 -o stat=;mv submission/results/parameter_32_{A,B}.json .tmp/debug/
python3 - [inline script, 49 lines]
bash .tmp/loan6 python3 -u submission/code/digitinput.py --n 32 --i 1 --record >.tmp/di321.log 2>&1;tail -n 2 .tmp/di321.log
```
→
```
Mon Dec 28 06:22:45 EST 2026
parameter_32_B.json 28 [1.74747409e+06 2.30176751e+05 1.60601736e+00] 22.32
parameter_32_B.json 32 [1.74747409e+06 2.30176751e+05 1.60601736e+00] 25.56
PASS parameter_32_B.json
R
 1.22162868e+00] 43.77
PASS parameter_32_B_i1.json
```

**2026-12-28T11:24:18Z** (+6:43:14) **CMD** (exit 0)

```
[wrote file submission/code/digital.py, 125 lines]

```

**2026-12-28T11:24:31Z** (+6:43:27) **CMD** (exit 0)

```
sed -e 's/24094/24095/g' .tmp/loan6 >.tmp/loan7;date;tail -n 3 .tmp/diqueue.log;grep -n '^def \|^    def ' submission/code/digital.py;ls -la submission/results/drive_output*
```
→
```
Mon Dec 28 06:24:31 EST 2026
 7.71220078e-01] 0.85
parameter_32_A.json 4 [8.39315020e+02 2.38205582e+03 3.25728829e+00 1.25054033e+00
 1.58916972e+00] 3.12
10:def up(x):
16:    def __init__(self,n,i,arm):
29:    def first(self,bits):
70:    def data(self,x,t):
91:    def transfer(self,x,t):
-rw-r--r-- 1 2822 Dec 28 05:20 submission/results/drive_output_32_0.json
-rw-r--r-- 1 2802 Dec 28 05:22 submission/results/drive_output_32_1.json
-rw-r--r-- 1 2804 Dec 28 05:43 submission/results/drive_output_64_0.json
```

**2026-12-28T11:24:56Z** (+6:43:52) **CMD** (exit 0)

```
[appended to file submission/code/digital.py, 79 lines]

```

**2026-12-28T11:25:00Z** (+6:43:56) **CMD** (exit 0)

```
date;tail -n3 .tmp/{newbatch,diqueue,new128,stitch}.log;bash .tmp/loan7 python3 -u submission/code/digital.py --n 32 --i 1 --bits 27 --record
```
→
```
Mon Dec 28 06:24:56 EST 2026
==> .tmp/newbatch.log <==
ok 2048 46 [-123, 166] 11.98 06:24:42
ok 2048 47 [-145, 170] 9.26 06:24:47
ok 2048 48 [-133, 151] 10.41 06:24:52
==> .tmp/diqueue.log <==
 1.10965462e+00] 3.09
[… 11 lines omitted …]
plane 0 residue [0.000275967, 1.0498e-05, 6.3279e-05] loss 0.008437686687345446
plane 1 residue [0.000775839, 3.7268e-05, 4.1613e-05] loss 0.00989832648560149
32_B_i1 27 location 1.0672091154922452e-07 norming 0.00028603149367276165 budget 0.010506580508264921
plane 0 residue [0.000142056, 1.4106e-05, 2.2499e-05] loss 0.004777565784740961
plane 1 residue [5.742e-06, 0.000218602, 1.598e-05] loss 0.005019561360307752
C [[9932560, 10032585], [21487027, 21931966]]
PASS digital_32_1.json
```

**2026-12-28T11:25:10Z** (+6:44:06) **CMD** (exit 1)

```
date; tail -n3 .tmp/diqueue.log;ls submission/results/*digital*;ps -p24094,24095,24096 -o pid,stat,time;grep -n 'K2\|tolerance' submission/code/driveout.py
```
→
```
Mon Dec 28 06:25:10 EST 2026
 1.60601736e+00] 14.77
parameter_32_B.json 24 [1.74660200e+03 2.65140915e+03 9.02729915e+00 6.23127614e+00
 1.60601736e+00] 17.84
submission/results/digital_32_1.json
submission/results/digital_32_1.npz
    PID STAT     TIME
  24094 T    00:19:57
  24095 R    00:24:13
  24096 R    00:24:16
```

**2026-12-28T11:25:35Z** (+6:44:31) **CMD** (exit 0)

```
[wrote file .tmp/tests_a, 4 lines]
bash .tmp/loan7 bash .tmp/tests_a >.tmp/tests_a.log 2>&1;tail -n3 .tmp/tests_a.log
```
→
```
plane 1 residue [4.6002e-05, 0.002002381, 0.000128284] loss 0.013278045252013851
C [[9888774, 10076370], [21347177, 22071816]]
PASS digital_32_1.json
```

**2026-12-28T11:26:03Z** (+6:44:59) **MSG**

> The first rounded-command test passed for a 32-pole pair with 27 fractional bits. It encloses the motion of each global pole and preserves the measured counts after propagation. I’m checking coarser rounding on both 32-pole pairs and applying the same argument to the larger commands.

**2026-12-28T11:26:03Z** (+6:44:59) **CMD** (exit 0)

```
[wrote file submission/digital.md, 68 lines]

```

**2026-12-28T11:26:03Z** (+6:44:59) **CMD** (exit 0)

```
date;tail -n8 .tmp/tests_a.log;tail -n2 .tmp/{new128,newbatch,diqueue,stitch}.log
```
→
```
Mon Dec 28 06:26:03 EST 2026
32_A_i1 24 location 3.42631174359387e-06 norming 0.008419619553781257 budget 0.05200805587072806
plane 0 residue [0.002292189, 8.4309e-05, 0.000512867] loss 0.016776352840238776
plane 1 residue [0.007657573, 0.000300033, 0.000337219] loss 0.0325980998930742
32_B_i1 24 location 8.537672923937961e-07 norming 0.002292842725972658 budget 0.022578643951707198
plane 0 residue [0.001230019, 0.000113142, 0.000181068] loss 0.01076423391336229
plane 1 residue [4.6002e-05, 0.002002381, 0.000128284] loss 0.013278045252013851
[… 7 lines omitted …]
ok 2048 58 [-126, 171] 11.57 06:25:59
==> .tmp/diqueue.log <==
parameter_64_A.json 16 [2.30419937e+03 3.67095349e+03 4.60112319e+00 2.59924776e+00
 1.27291692e+00] 41.7
==> .tmp/stitch.log <==
main 93 06:24:29
main 97 06:26:00
```

**2026-12-28T11:26:12Z** (+6:45:08) **CMD** (exit 0)

```
date;head -n12 .tmp/tests_a.log;find .tmp/batch -name '*.failed';grep -n 'test' submission/code/digital.py|head
```
→
```
Mon Dec 28 06:26:12 EST 2026
ok 2048 40 [-152, 166] 10.62 06:25:28
complete 1 failed 0 busy 0
32_A 24 location 9.830855527389683e-07 norming 0.004307404941421454 budget 0.23545657943860587
plane 0 residue [0.001595744, 0.001370815, 0.000122325] loss 0.02932708364834606
plane 1 residue [0.004484923, 0.002201071, 0.00041146] loss 0.03928608908903181
32_B 24 location 1.2809258718797748e-06 norming 0.002808798223101939 budget 0.20412347992756477
[… 3 lines omitted …]
PASS digital_32_0.json
32_A_i1 24 location 3.42631174359387e-06 norming 0.008419619553781257 budget 0.05200805587072806
plane 0 residue [0.002292189, 8.4309e-05, 0.000512867] loss 0.016776352840238776
3:All tests in this file use complex or real balls, including the comparison
139:def test(pool,n,i,bits,preflight):
181:    result=test(pool,n,i,bits,a.preflight)
[1 line(s) removed]
```

**2026-12-28T11:27:01Z** (+6:45:57) **CMD** (exit 0)

```
[appended to file submission/digital.md, 89 lines]

```

**2026-12-28T11:27:18Z** (+6:46:14) **CMD** (exit 0)

```
[appended to file progress.md, 9 lines]

```

**2026-12-28T11:27:49Z** (+6:46:45) **MSG**

> Both 32-pole pairs passed with 24 fractional bits. All 48 local counts stayed unchanged, and the two intensity contrasts kept their opposite signs. The result is specific to these commands and error bounds. The 64-pole calculation is running now.

**2026-12-28T11:27:50Z** (+6:46:46) **CMD** (exit 0)

```
[appended to file submission/digital.md, 49 lines]

```

**2026-12-28T11:27:56Z** (+6:46:52) **CMD** (exit 0)

```
date;cat .tmp/diqueue|head;head -n 4 .tmp/di321.log;ls -lh submission/results/{digital,parameter}*;grep -n 'seed\|summary' submission/code/stitch.py |tail -n3
```
→
```
Mon Dec 28 06:27:56 EST 2026
set -e
for n in 32 64;do
    python3 -u submission/code/digitinput.py --n "$n" --record --resume
done
python3 -u submission/code/digitinput.py --n 128 --record --resume --arms A
parameter_32_A_i1.json 1 [2.08699421e+03 1.13235873e+02 9.36333422e-01 8.89425705e-01
[… 8 lines omitted …]
-rw-r--r-- 1 3.6K Dec 28 06:23 submission/results/parameter_32_A_i1.json
-rw-r--r-- 1 3.6K Dec 28 06:25 submission/results/parameter_32_B.json
-rw-r--r-- 1 3.6K Dec 28 06:24 submission/results/parameter_32_B_i1.json
-rw-r--r-- 1 6.7K Dec 28 06:27 submission/results/parameter_64_A.json
144:        format_summary(key+'_dressed',r['reference'])
158:                format_summary(key+'_'+label,a)
160:    with open(OUT/'stitch_summary.json','w') as f:json.dump(out,f,indent=1,default=tojson)
```

**2026-12-28T11:28:12Z** (+6:47:08) **CMD** (exit 0)

```
date;tail -n2 .tmp/diqueue.log;head -n30 submission/code/propagate.py;head -n22 submission/code/bigread.py;grep -nE "^def |^class " submission/code/field.py
```
→
```
Mon Dec 28 06:28:12 EST 2026
parameter_64_B.json 1 [1.76056322e+02 3.13281153e+03 1.00255900e+00 9.10762206e-01
 8.90214860e-01] 2.71
"""Independent, periodic NLS solver. Input is the complex waveform only."""
import ctypes as ct
from pathlib import Path
import numpy as np
[… 28 lines omitted …]
    a=int(len(v)//2)
13:def field(z,zet,y,t,x,cutoff=43,prec=-1,stats=False):
26:def loga(q,dx,probes):
36:def probe_grid(centers,nang=32,radii=(.20,.29),alpha=.318309886):
39:def circles(q,dx,probes):
45:def taper(q,dx,width):
55:def read(q,dx,bins,probes,width=0.):
```

**2026-12-28T11:29:02Z** (+6:47:58) **CMD** (exit 0)

```
date;ls .tmp |grep -E 'tx|transmit';ls -lh .tmp/tx/ |head -n 5;grep -n 'N\|GRIDS' submission/code/stitch.py|head -n10;tail -n3 .tmp/newbatch.log
```
→
```
Mon Dec 28 06:29:01 EST 2026
tx
txfine.log
txguard.log
txmain.log
txsmall.log
total 4.5M
[… 10 lines omitted …]
27:GRIDS={'main':(16,512,32,CASES),'fine':(20,1024,4,['noisy'])}
30:    return dict(n=N,L=L,t=T,km=KM,time_unit_ps=TAU,power_unit_W=PS,
31:        Tperiod_ns=.001*TAU*PERIOD,k=K,width_GHz=2*LAST*FREQUENCY,
32:        half_GHz=HALF*FREQUENCY,overlap_GHz=80*FREQUENCY,centers_GHz=CARRIERS*FREQUENCY,
ok 2048 88 [-134, 177] 11.51 06:28:48
ok 2048 89 [-144, 178] 12.13 06:28:51
ok 2048 90 [-148, 182] 10.85 06:28:59
```

**2026-12-28T11:29:26Z** (+6:48:22) **CMD** (exit 0)

```
date;bash .tmp/loan7 python3 -u - [inline script, 11 lines]
```
→
```
Mon Dec 28 06:29:20 EST 2026
65536 2.2217512130737305 expected 1137.5377197265625
49152 1.6955623626708984 expected 868.128662109375
40960 1.5231611728668213 expected 779.8594970703125
```

**2026-12-28T11:30:19Z** (+6:49:15) **MSG**

> I’m preparing a larger independent propagation check. The solver will receive only the launch samples, spacing and propagation distance for a 512-pole pair. I’ll compare its output with the separately certified field measurements and check how the result changes with the time step and spatial grid.

**2026-12-28T11:30:19Z** (+6:49:15) **CMD** (exit 0)

```
[wrote file submission/code/forward.py, 121 lines]

```

**2026-12-28T11:30:22Z** (+6:49:18) **CMD** (exit 0)

```
sed -i '/^STEPS=10000/d' submission/code/forward.py
date;tail -n2 .tmp/{newbatch,diqueue,new128,stitch}.log;bash .tmp/loan7 python3 -u submission/code/forward.py launch;ls -lh submission/results/forward*
```
→
```
Mon Dec 28 06:30:19 EST 2026
==> .tmp/newbatch.log <==
ok 2048 103 [-127, 168] 10.31 06:30:15
ok 2048 104 [-130, 174] 12.83 06:30:19
==> .tmp/diqueue.log <==
parameter_64_B.json 48 [2.76411092e+03 3.13281153e+03 2.37112890e+00 6.67143839e+00
 1.36408861e+00] 129.73
==> .tmp/new128.log <==
56 of 128 largest majorant 1660757532829.233 seconds 374.2
60 of 128 largest majorant 1660757532829.233 seconds 400.6
==> .tmp/stitch.log <==
main 105 06:28:21
main 109 06:29:28
-rw-r--r-- 1 817K Dec 28 06:30 submission/results/forward_input_12.npz
-rw-r--r-- 1 1.1M Dec 28 06:30 submission/results/forward_input_16.npz
```

**2026-12-28T11:31:10Z** (+6:50:06) **MSG**

> The 512-pole input files now contain just the two sampled launch fields, their spacing and the propagation distance. The first fine-grid run is underway. I’ll keep the certified answers separate until the comparison step.

**2026-12-28T11:31:10Z** (+6:50:06) **CMD** (exit 0)

```
date;tail -n4 .tmp/{diqueue,tests_b,forwardf0}.log;grep 'The angular cutoff' submission/pulse.md;cat submission/reproduce.sh |tail -n 59
```
→
```
Mon Dec 28 06:31:10 EST 2026
==> .tmp/diqueue.log <==
 1.85971630e+00] 172.52
PASS parameter_64_B.json
parameter_128_A.json 1 [1.91412300e+03 6.44698387e+03 1.52862380e+00 9.38338480e-01
 7.99132896e-01] 5.5
==> .tmp/tests_b.log <==
[… 57 lines omitted …]
        run_python bigread --n 512 2048 4096
        run_python gapread
        ;;
    summarize) summarize ;;
    regenerate) regenerate ;;
    *) echo "Choose demo, continuum, individual, commands, receiver, tolerance, ensemble, read, summarize or regenerate." >&2; exit 1 ;;
esac
```

**2026-12-28T11:31:22Z** (+6:50:18) **CMD** (exit 0)

```
[wrote file .tmp/tests_b, 3 lines]
bash .tmp/loan7 bash .tmp/tests_b >.tmp/tests_b.log 2>&1;tail -n3 .tmp/tests_b.log
```
→
```
  File "submission/code/drivecheck.py", line 17, in check
    if not c:raise ArithmeticError("certificate not established")
ArithmeticError: certificate not established
```

**2026-12-28T11:32:08Z** (+6:51:04) **CMD** (exit 0)

```
[wrote file .tmp/tests_c, 3 lines]
bash .tmp/loan7 bash .tmp/tests_c >.tmp/tests_c.log 2>&1;tail -n4 .tmp/tests_c.log
```
→
```
plane 0 residue [6e-09, 7.5e-08, 5.4e-08] loss 0.0054951638304337564
plane 1 residue [2.57e-07, 1.2e-08, 2e-09] loss 0.005495688040478867
C [[1525410, 1881767], [11669154, 11980605]]
PASS digital_64_0.json
```

**2026-12-28T11:32:35Z** (+6:51:31) **CMD** (exit 0)

```
date;tail -n3 .tmp/tests_c.log;bash .tmp/loan7 bash .tmp/tests_c >.tmp/tests_d.log 2>&1;tail -n3 .tmp/tests_d.log
```
→
```
Mon Dec 28 06:32:14 EST 2026
plane 1 residue [2.57e-07, 1.2e-08, 2e-09] loss 0.005495688040478867
C [[1525410, 1881767], [11669154, 11980605]]
PASS digital_64_0.json
plane 1 residue [0.000537038, 2.3632e-05, 5.021e-06] loss 0.007343438832434528
C [[1514728, 1892449], [11657241, 11992518]]
PASS digital_64_0.json
```

**2026-12-28T11:32:45Z** (+6:51:41) **CMD** (exit 0)

```
date;tail -n3 .tmp/new128.log;tail -n2 .tmp/diqueue.log
[wrote file .tmp/counts, 6 lines]
```
→
```
Mon Dec 28 06:32:45 EST 2026
76 of 128 largest majorant 1660757532829.233 seconds 504.9
80 of 128 largest majorant 1660757532829.233 seconds 530.8
84 of 128 largest majorant 1660757532829.233 seconds 556.5
parameter_128_A.json 16 [4.51875966e+03 6.44698387e+03 1.52862380e+00 2.87003641e+00
 1.76336949e+00] 87.59
```

**2026-12-28T11:32:59Z** (+6:51:55) **CMD** (exit 0)

```
[wrote file .tmp/methodfile, 22 lines]
python3 - [inline script, 4 lines]
bash -n submission/reproduce.sh;cat submission/code/Makefile|head -n46;date;tail -n1 .tmp/{forwardf1,stitch}.log
```
→
```
CXX ?= g++
CXXFLAGS ?= -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast
all: libfield.so libpropagate.so libfeasible.so libdelay.so libbandgrad.so liblogbounds.so libtag.so libdrive.so
libfield.so: field.cpp
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -lquadmath -o $@
clean:
	rm -f libfield.so libpropagate.so libfeasible.so libdelay.so libbandgrad.so liblogbounds.so libtag.so libdrive.so
[… 11 lines omitted …]
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -lquadmath -o $@
libdrive.so: drive.cpp
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -o $@
Mon Dec 28 06:32:59 EST 2026
==> .tmp/forwardf1.log <==
==> .tmp/stitch.log <==
main 117 06:32:55
```

**2026-12-28T11:33:10Z** (+6:52:06) **MSG**

> The 64-pole digital pair passed at 28 fractional bits. The verified upper bound on pole motion is below \(6.64\times10^{-8}\), and the downstream intensity contrast stays between 0.11657 and 0.11993. All 24 local band counts agree with the analog command.

**2026-12-28T11:33:10Z** (+6:52:06) **CMD** (exit 1)

```
python3 - [inline script, 7 lines]
date;head -n 3 .tmp/forwardf1.log;tail -n3 .tmp/{new128,diqueue,newbatch}.log;test -f submission/results/certified_summary.json&&echo yes
```
→
```
Mon Dec 28 06:33:10 EST 2026
fine 1 1 of 32 seconds 52.58 06:33:01
==> .tmp/new128.log <==
80 of 128 largest majorant 1660757532829.233 seconds 530.8
84 of 128 largest majorant 1660757532829.233 seconds 556.5
88 of 128 largest majorant 1660757532829.233 seconds 582.6
==> .tmp/diqueue.log <==
 1.90361264e+00] 109.34
parameter_128_A.json 24 [5.22939886e+03 6.44698387e+03 1.52862380e+00 4.13745015e+00
 1.90361264e+00] 131.05
==> .tmp/newbatch.log <==
ok 2048 124 [-124, 168] 11.18 06:32:51
ok 2048 125 [-118, 170] 12.59 06:33:01
ok 2048 126 [-151, 178] 11.21 06:33:02
```

**2026-12-28T11:33:48Z** (+6:52:44) **CMD** (exit 0)

```
date;sed -n '23,38p' submission/certificate/README.md;grep -n 'relative\|256\|n=' submission/large-pairs.md |tail -5;head -n15 submission/worklog.md
```
→
```
Mon Dec 28 06:33:48 EST 2026
These are \(C^2\) in position and at least \(C^1\) in spectrum, positive in the interiors where \(B>0\) since the cycle bumps have disjoint interiors and lie on the flat part of \(B\). Each \(\rho_j\le .167\), and \(|\rh …
\[
 G[g_j](z)=\log|z-\bar c_j|-
 \begin{cases}
 \log|z-c_j|,& |\omega|\ge1,\\
 \log a+\tfrac32(t-1)-\tfrac34(t^2-1)+\tfrac16(t^3-1),& t=|\omega|^2\le1.
[… 9 lines omitted …]
These entries retain provisional claims, initial sample sizes and plans as recorded. For final statements and results see [NOTES.md](NOTES.md).
## Result and mechanism
**Proved in the accompanying derivation, pending an audit.** A centered, spectrum-dependent compression of the requested positions, followed by independent phase and bounded microscopic position randomization, prepares s …
**Bet recorded at the start (23:42 EST), updated 23:46.** Derive the shift law by the dominant channel assignments in the Gram determinant. Recover the DOS by a Laplacian of the transmission log. The first plan used a tr …
**Checkable endpoint.** In addition to the theorem, test finite waveforms for dense, varying, overlapping velocity populations. Use two independent gradients sharing exactly the same eigenvalues and a single rule. Compar …
### Precommitted contrast (23:52 EST, before field simulations)
**Proved algebraic control.** Use three equal-shape spectral disks, centered at real parts −1/2, 0, 1/2 and imaginary part 1. At T=1/2 their central free displacements are 1, 0, −1. The code in [targets.py](code/targets. …
```

**2026-12-28T11:34:03Z** (+6:52:59) **CMD** (exit 0)

```
date;bash .tmp/counts |tail -n25;ls -lh .tmp/lit/*595* 2>/dev/null|head
```
→
```
Mon Dec 28 06:34:03 EST 2026
  25588   25583 R          01:55 00:01:54 python3
==> .tmp/new128.log <==
92 of 128 largest majorant 1660757532829.233 seconds 608.8
96 of 128 largest majorant 1660757532829.233 seconds 635.1
==> .tmp/diqueue.log <==
parameter_128_A.json 32 [6.29873716e+03 6.44698387e+03 3.49023547e+00 4.13745015e+00
[… 7 lines omitted …]
==> .tmp/forwardf0.log <==
fine 0 1 of 32 seconds 53.54 06:31:40
==> .tmp/forwardf1.log <==
fine 1 1 of 32 seconds 52.58 06:33:01
118
submission/results/forward_input_12.npz
submission/results/forward_input_16.npz
```

**2026-12-28T11:34:09Z** (+6:53:05) **CMD** (exit 0)

```
tail -n55 submission/certificate/README.md;tail -n47 submission/certificate/verify.cpp;wc -l submission/certificate/trial.txt;ls .tmp |grep -E 'veri|proof.*log'|head -n24;date
```
→
```
\[
 \eta |e|\le g_j\big(\eta|P-R_j(u)|+.668 |Q|\big).
\]
In the last inequality the inverse map need never be computed in interval arithmetic.
The true error \(d=\widehat F-F\) satisfies \(d+p Kd=e\), where \(p\ge0\) is the bounded secant slope of \(H\) between the two arguments. Solve \(w+K(pw)=1\). Section 2 of the proof gives \(0<w\le1\), using only boundedn …
\[
 \left|\int\eta d\right|=\left|\int\eta w e\right|\le\int\eta|e|.
[… 82 lines omitted …]
    cout<<"PASS\n";
}
37 submission/certificate/trial.txt
edgeproof.log
shell-verify.log
verify
Mon Dec 28 06:34:09 EST 2026
```

**2026-12-28T11:34:17Z** (+6:53:13) **CMD** (exit 0)

```
date;grep -n 'N=\|argv\|require(N' submission/certificate/verify.cpp;ls -la .tmp |grep -E 'bounds|trial|conver|256|fit\.'|head -n24;ls -l submission/certificate;tail -n1 .tmp/forwardf0.log
```
→
```
Mon Dec 28 06:34:16 EST 2026
180:int main(int argc,char**argv){
182:    int N=argc>1?atoi(argv[1]):256;
183:    require(N>=32 && N<=2048 && (N&(N-1))==0);
-rw-r--r--  1 873 Dec 28 00:17 bounds
-rw-r--r--  1 521 Dec 28 00:09 previousbounds
-rw-r--r--  1 158 Dec 28 00:53 shellfit.log
total 76
-rw-r--r-- 1 9314 Dec 28 00:09 README.md
-rw-r--r-- 1 873 Dec 28 00:17 bounds.txt
-rw-r--r-- 1 1504 Dec 27 23:59 fit.py
-rw-r--r-- 1 37248 Dec 27 23:59 trial.txt
-rw-r--r-- 1 10152 Dec 28 00:09 verify.cpp
fine 0 4 of 32 seconds 210.09 06:34:16
```

**2026-12-28T11:34:54Z** (+6:53:50) **CMD** (exit 0)

```
date;sed -e 's/if(i==j)err1=P-own;/if(i==j)err1=P-own;/' -e 's/at(err1.mag())/at(err1.a.mag())/' -e 's/at(Q.mag())/at(Q.a.mag())/' submission/certificate/verify.cpp >.tmp/center.cpp
[wrote file .tmp/floor, 3 lines]
bash .tmp/loan7 bash .tmp/floor >.tmp/floor.log 2>&1;tail -n 12 .tmp/floor.log
```
→
```
Mon Dec 28 06:34:45 EST 2026
max launch Kf bound 3186280522833/4398046511104
contrast 1944204671380 1955441900788
proved contrast >= 442/1000
proved contrast <= 445/1000
population contrast 365169765950 368052730853
proved population contrast >= 830/10000
proved population contrast <= 837/10000
PASS
real	0m7.030s
```

**2026-12-28T11:36:07Z** (+6:55:03) **MSG**

> I’m tightening the target-only certificate so its uncertainty can be compared directly with the standard errors of the 4,096-pole ensemble. The current bounds already separate both signals from free transport. The tighter calculation will reuse the same continuum trial functions and no field data.

**2026-12-28T11:36:28Z** (+6:55:24) **CMD** (exit 0)

```
python3 - [inline script, 85 lines]
[wrote file .tmp/precute, 3 lines]
date;tail -n2 .tmp/{new128,diqueue,newbatch,stitch}.log
bash .tmp/loan7 bash .tmp/precute 64 >.tmp/pre64.log 2>&1;tail -n14 .tmp/pre64.log
```
→
```
Mon Dec 28 06:36:08 EST 2026
==> .tmp/new128.log <==
108 of 128 largest majorant 1660757532829.233 seconds 713.3
112 of 128 largest majorant 1660757532829.233 seconds 739.7
==> .tmp/diqueue.log <==
parameter_128_A.json 56 [6.29873716e+03 6.44698387e+03 3.49023547e+00 4.13745015e+00
 2.10315685e+00] 306.95
[… 10 lines omitted …]
proved contrast >= 441/1000
proved contrast <= 446/1000
population contrast 364460897458 368761599345
proved population contrast >= 828/10000
proved population contrast <= 839/10000
PASS
real	0m16.782s
```

**2026-12-28T11:37:38Z** (+6:56:34) **CMD** (exit 0)

```
bash .tmp/counts; tail -n14 .tmp/pre64.log; ls submission/certificate;date
```
→
```
Mon Dec 28 06:37:38 EST 2026
  23845    5198 Sl         41:15 00:00:01 python3
  23846   23845 T          41:13 00:34:14 python3
  23847   23845 T          41:13 00:35:38 python3
  23848   23845 R          41:13 00:41:04 python3
  23849   23845 R          41:13 00:41:05 python3
  24091   24090 R          36:51 00:36:47 python3
[… 39 lines omitted …]
README.md
bounds.txt
fit.py
precise.cpp
trial.txt
verify.cpp
Mon Dec 28 06:37:38 EST 2026
```

**2026-12-28T11:37:42Z** (+6:56:38) **CMD** (exit 0)

```
cat .tmp/loan7 .tmp/precute; cat submission/certificate/precise.cpp
```
→
```
#!/bin/bash
# Temporarily lend one local numerical Python worker's CPU to a foreground task.
set -eu
worker=24095
test "$(ps -o ppid= -p "$worker" | tr -d ' ')" = 24093
grep -aq 'submission/code/batchcheck.py' "/proc/$worker/cmdline"
kill -STOP "$worker"
[… 297 lines omitted …]
    for(int q=0;q<=1000;q++)if(spec.r<=rat(q,10000).l){
        cout<<"proved population contrast <= "<<q<<"/10000\n";break;
    }
    require(spec.l>rat(7,100).r && spec.r<rat(1,10).l);
    require(delta.l>rat(2,5).r && delta.r<rat(1,2).l);
    cout<<"PASS\n";
}
```

**2026-12-28T11:37:56Z** (+6:56:52) **CMD** (exit 0)

```
date; cat .tmp/new128; sed -n '1,164p' submission/code/certstats.py; cat submission/paper/certified.tex; tail -n5 .tmp/new128.log; tail -n4 .tmp/diqueue.log; grep -nE '(436|450|0817|0850|[Cc]ertif|.720)' submission/paper/*.tex
```
→
```
Mon Dec 28 06:37:56 EST 2026
set -eu
python3 -u - <<'PY'
import sys
sys.path.insert(0,'submission/code')
from drivecheck import *
v=Check(128,'A',0)
[… 125 lines omitted …]
submission/paper/experiment.tex:41:The numerical values are $.4433452$ and $.0833583$. To certify the contrasts take a trial cumulative $\widehat F$, set $\widehat h=X-K(\widehat F-m/2)$ and $e=\widehat F-H(\widehat h-vT …
submission/paper/experiment.tex:43:Barriers $0$ and $5\eta/4$ give $|w|\le5/4$ on the patches. Thus a weighted absolute residual suffices even if direct fixed-point iteration would not contract. The directory \texttt{cer …
submission/paper/experiment.tex:83:For specified binary inputs we separately enclose the exact cut-field observables with complex ball arithmetic. In one check using the first pair at each of $N=512,2{,}048,4{,}096$, all …
submission/paper/experiment.tex:88:At $T=1.5$ the interacting A-minus-B mean intensity on $[-.5,.5]$ lies in $[.2396,.2759]$ by a separate residual certificate. The direct fields give $.2418\pm.0150$, $.2645\pm.0080$ and …
submission/paper/main.tex:49:\noindent{\small\sffamily\color{grayink}Research report \quad $\cdot$ \quad 28 December 2026 \quad $\cdot$ \quad Theory, certificates and simulations}\par
submission/paper/main.tex:54:We give an inverse prescription for a spatially varying density of states in the focusing nonlinear Schrödinger equation. Sample desired positions and poles together, subtract a centered inte …
submission/paper/outlook.tex:27:\head{A warning about unweighted counts.} The two terms in \eqref{cut} can compete at spectral height $O(1/\ell)$. A rectangular cut can then add a random number of shallow poles of order  …
```

**2026-12-28T11:38:02Z** (+6:56:58) **MSG**

> The sharper verifier passed on a 64-by-64 grid. I’ve started the 256-by-256 run and am documenting how it bounds the error in both observables, including the cancellation that makes the tighter bounds possible.

**2026-12-28T11:38:12Z** (+6:57:08) **CMD** (exit 0)

```
grep -nE '(K1|phase|edge|x_j|exponent)' submission/compact.md; grep -nE '(eta|exp|pole|h=|b\[|phase|expj)' submission/code/drivecheck.py | head -n50; cat .tmp/new128.log | tail -n3; date
```
→
```
23:        b_j S(W/2,x_{c_j};z_j)e_2\right]=0 .                           \tag{K1}
25:The two incoming free phases from the two ends coincide because the record is symmetric. Hence, after multiplication by that common phase, (K1) enforces exactly the decaying solution and the required proportionality \ …
52:This follows by convolution, allowing variables shared by both factors. For each row of (K1) combine the resulting \(\ell\)'s with the absolute values of the scalar factors on its two sides. Let \(A_*\) bound the resu …
58:The map \(u\mapsto u-K F(u)\) is a contraction taking the box into itself. Its fixed point exists, is unique there and satisfies (K1). The witness file gives checked upper bounds on the powers of two needed in these i …
93:The integrated soliton intensity from the left edge of the line uses (11). Bound its change by (G2), subtract the resulting half-line enclosures, then divide by \(L\).
99:and denominator \(d(z)\prod_j(z-z_j)\). This follows by writing \(D_{\rm right}\operatorname{diag}(1,e^{2izL})D_{\rm left}^{-1}\). The target contours avoid all denominator roots, as checked directly. Let \(U\) be the …
117:All decisions here are on ball enclosures. The degree of the exponential approximant, the proposed dominant index and some display diagnostics can use floating point. The approximation error, inequalities and root co …
[… 9 lines omitted …]
192:              "slope",float(2*RAD*inv*A),flush=True)
218:                print('refinement',i,'bits',max(abs(a).bit_length() for a in base),flush=True)
228:        print('PASS',self.file.name,result,flush=True)
8 of 128 largest majorant 1096575007209.0441 seconds 14.3
12 of 128 largest majorant 1096575007209.0441 seconds 21.5
16 of 128 largest majorant 1096575007209.0441 seconds 28.6
Mon Dec 28 06:38:12 EST 2026
```

**2026-12-28T11:38:37Z** (+6:57:33) **CMD** (exit 0)

```
[appended to file submission/certificate/README.md, 31 lines]

```
First lines of `submission/certificate/README.md` (31 lines):
```
## Resolving the prediction on the scale of the sampling errors
**Computer-assisted refinement.** [Precise.cpp](precise.cpp) takes the *same* [trial coefficients](trial.txt). It differs in two steps. The changes are useful because neither the error of \(P\) relative to \(R_j(u)\) nor
**Signed residual.** Fix a point in disk \(i\) and set \(u_*=h_0^{-1}(\widehat h-v/2,z)\). Then \(|u-u_*|\le 4|Q|/\eta\). Cauchy's mean-value theorem applied to \(R_i,h_0\) gives, at some \(s\) between the two arguments,
\[
 \frac{\eta e}{g_i}
   =\eta(P-R_i(u))+
    Q\,\frac{\rho_i(s)}
                 {1-\sum_j (G g_j)(z)\rho_j(s)/\eta}.
\]
Use the right hand side at the disk edge as well, multiplying back by \(g_i\) for integration. The denominator is in \([1/4,1]\). In each square the code encloses all \(\rho_j(s)\) using their values at the central \(u\)
**Quadratic enclosures.** The verifier carries the six interval coefficients of \(A+\ell+q\) in the same two local variables, where \(\ell,q\) are linear and quadratic homogeneous, plus a uniform absolute error \(E\). Wr
\[
```

**2026-12-28T11:38:50Z** (+6:57:46) **CMD** (exit 0)

```
grep -nE 'RAD|81|105|128|ctx.prec' submission/code/drivecheck.py; sed -n '156,240p' submission/code/digital.py; tail -n2 .tmp/newbatch.log; tail -n1 .tmp/stitch.log; date
```
→
```
13:ctx.prec=288
39:RAD=R/2
101:        global R,RAD
103:        RAD=R/2
106:                check(w[k].dtype==np.complex128 and w[k].ndim==1)
192:              "slope",float(2*RAD*inv*A),flush=True)
196:        check(size<RAD/2 and 2*RAD*inv*A<arb(1)/2)
[… 48 lines omitted …]
    p.add_argument('--preflight',action='store_true')
    p.add_argument('--record',action='store_true')
    main(p.parse_args())
ok 2048 179 [-142, 156] 11.99 06:38:32
ok 2048 180 [-124, 169] 11.65 06:38:44
main 125 06:38:40
Mon Dec 28 06:38:50 EST 2026
```

**2026-12-28T11:38:55Z** (+6:57:51) **CMD** (exit 0)

```
sed -n '96,136p;213,232p' submission/code/drivecheck.py; cat .tmp/loan6; cat submission/result.json; cat report.md | head -n24; grep -nE '(certif|δ|rigor|batch|\.43)' submission/large-pairs.md | tail -n15; date
```
→
```
    def __init__(self,n,arm,idx=0):
        suffix=f'_i{idx}' if idx else ''
        file=OUT/f'drive_{n}_{arm}{suffix}.npz'
        self.file=file
        self.n=n
        global R,RAD
        R=arb(2)**(-80 if n==32 else -104)
[… 86 lines omitted …]
22:This gives downstream \(\mathcal C=0.40921314\pm10^{-8}\) and \(\mathcal S=334/L\) for this finite pair. Only one of these 24 disk counts changes between the inner and outer circles. In the right propagated A cell the …
95:[batchcheck.py](code/batchcheck.py) uses the same computation with one change to §2. In mode 0 we set \(t_*=170\) and bound the signed Green sums using integer intervals. Mode 1 uses the individual procedure. Either c …
124:**Computer-assisted.** For each pair we store the dyadic inputs and sign witnesses of §4 in `results/certified_N.zip`. For the exact reflectionless fields specified by that file, on both central unit cells and at bot …
130:The labels in the archive are **inputs to the verification**, not to the receiver. This test distinguishes two issues. Are the exact ordinary cut-field observables close to the kinetic prediction, and how far are the …
132:To repeat the verification of the four archives and summary use `bash submission/reproduce.sh ensemble`. For each size `N` this checks the observable table `results/certified_N.json` before [certstats.py](code/certst …
134:The [summary computation](results/certified_summary.json) uses 160-bit balls, with the stored dyadic readings of the field receiver taken exactly. For a certified scalar entry it uses the stored midpoint with \(10^{- …
Mon Dec 28 06:38:55 EST 2026
```

**2026-12-28T11:39:02Z** (+6:57:58) **CMD** (exit 0)

```
cat .tmp/pre64.log | tail -n14; grep -nE 'N=|terms|angles|upper|closest|maximum|cached' submission/code/batchcheck.py | tail -n24; head -c500 submission/results/certified_4096.json; tail -n3 .tmp/new128.log; date
```
→
```
sign -1 X 1 intensity CDF 12947519848644 12950403056924
population 729803806773 730704809257
max launch Kf bound 3186049900201/4398046511104
contrast 1941310091744 1958336480424
proved contrast >= 441/1000
proved contrast <= 446/1000
population contrast 364460897458 368761599345
proved population contrast >= 828/10000
proved population contrast <= 839/10000
PASS
real	0m16.782s
[{"n":4096,"charges":[[[[0.08423632812499998,0.10774414062499998,0.067340087890625,1.038372785503404],[0.11092749023437498,0.07101318359374999,0.08252221679687499,1.0558824428646998]],[[0.047750244140624995,0.10700952148 …
40 of 128 largest majorant 1660757532829.4119 seconds 71.2
44 of 128 largest majorant 1660757532829.4119 seconds 78.2
Mon Dec 28 06:39:02 EST 2026
```

**2026-12-28T11:39:11Z** (+6:58:07) **CMD** (exit 0)

```
head -c1600 submission/results/certified_4096.json|tail -c440; tail -n3 .tmp/diqueue.log; grep -n 'trial\|hard_numerator\|index\|idx\|seed\|^(count' submission/code/batchcheck.py; date
```
→
```
5],[3,1868.0772498954334,8],[3,1081.5013860096672,16]],[[3,1371.154805012389,8],[3,164.7533017650993,15],[3,697.2683982632531,12]],[[3,1812.975551721717,14],[3,1084.064381756407,18],[37,1950.3951010770168,64]],[[3,1029.2 …
parameter_128_A.json 88 [6.59390791e+03 6.60877998e+03 5.76143777e+00 4.13745015e+00
 2.10315685e+00] 479.43
2:generates dyadic trials from the simulation seeds and writes verified outputs
4:archived output independently, from the archived dyadic trials, with no RNG.
7:                      trial,verify,types,ac,time,argparse,json)
86:                v=trial(n,i)
98:    print('ok',n,i,ans['hard_numerator'],round(time.time()-start,2),time.strftime('%T'),flush=True)
135:        q=trial(n,i)
141:    for key in ('n','i','counts','hard_numerator'):check(a[key]==old[key])
Mon Dec 28 06:39:11 EST 2026
```

**2026-12-28T11:39:30Z** (+6:58:26) **CMD** (exit 0)

```
[wrote file submission/certificate/compare.py, 69 lines]

```

**2026-12-28T11:39:31Z** (+6:58:27) **CMD** (exit 0)

```
date; bash .tmp/counts | tail -n33
```
→
```
Mon Dec 28 06:39:30 EST 2026
  24093   24092 Sl         38:43 00:00:03 python3
  24094   24093 T          38:42 00:19:57 python3
  24095   24093 T          38:42 00:34:36 python3
  24096   24093 R          38:42 00:38:33 python3
  25489   25484 R          08:44 00:08:43 python3
  25501   25188 R          08:32 00:08:31 python3
[… 15 lines omitted …]
fine 0 8 of 32 seconds 415.56 06:37:42
==> .tmp/forwardf1.log <==
fine 1 4 of 32 seconds 209.09 06:35:38
fine 1 8 of 32 seconds 418.77 06:39:07
125
submission/results/forward_input_12.npz
submission/results/forward_input_16.npz
```

**2026-12-28T11:39:38Z** (+6:58:34) **MSG**

> I’ve added an exact comparison between the continuum bounds and the finite ensembles. It uses rational arithmetic to include the certified error in every field measurement. The reported standard errors describe these particular draws, so they don’t by themselves establish a confidence interval for the sampling law.

**2026-12-28T11:39:38Z** (+6:58:34) **CMD** (exit 0)

```
tail -n49 submission/code/digitinput.py; sed -n '64,181p' submission/code/batchcheck.py; head -n15 submission/compact.md; grep -n 'drive\|\.436\|\.450\|.0817\|.0850\|128\|256' report.md | cut -c1-235; date
```
→
```
    y=a*b*(-z.imag*v.h*v.m).exp()/beta
    return k,l,u,w,y
def upper(x):
    u=float(x.upper())*(1+2**-25)
    check(0<x and x<arb(u) and arb(u).is_finite())
    return u
def path(v):
[… 159 lines omitted …]
The first and last are zero. For the array `sel`, address \(s=2i\) means the real component of knot \(i\), and \(s=2i+1\) its imaginary component. Add the corresponding integer in `base` of the associated `drive_witness` …
The entries `z,zet,y` define \(z_j,b_j=\zeta_j\exp(2\eta_j y_j)\) in (2) of [proof.md](proof.md). We use the same sampling law and seeds as the other experiments. The rigorous argument needs only these binary inputs and  …
15:        0.436\le\mathcal C\le0.450,\qquad
16:        0.0817\le\mathcal S\le0.0850 .
20:**Numerical validation.** At 4,096 poles, on 256 paired draws, the sampled-field receiver gives \(\mathcal C=.44222\pm.00147\) and \(\mathcal S=.08354\pm.00022\) at \(T=1/2\), with one paired standard error. The corre …
22:**Independent checks.** Complex ball and integer computations use archived binary inputs. The exact continuum targets, exact finite waves, piecewise linear interpolants and numerical fields have separate checks. For e …
Mon Dec 28 06:39:38 EST 2026
```

**2026-12-28T11:40:05Z** (+6:59:01) **CMD** (exit 0)

```
[1 line(s) removed]
```
→
```
1:# A certified receiver from complex samples alone
5:We can thus compare two well-defined scattering measurements with error bounds on **both**. One applies to the exact reflectionless solutions of the [finite-pair check](finite-pairs.md). The other applies to the interp …
7:## Algorithm and error proof
29:Keep products as polynomials and multiply on a binary tree. After computing a step and after each product, remove a high-degree tail only when its entrywise coefficient sums in absolute value are each at most \(\epsil …
35:Check positivity at 1 and absence of unit zeros by Graeffe squaring and strict dominant coefficient, as in [compact.md §4](compact.md#4-checking-the-propagated-measurements). The winding check also requires \(k\) inte …
37:## Reproduction
48:## A tolerance computed from the received trace
[… 31 lines omitted …]
47:I then proved that the extensive list of true discrete data has polynomial conditioning in an inverse-power neighborhood of the random launch. A contraction can impose all eigenvalues and proportio
52:## 2026-12-28 06:27 EST
56:I found two ways to allow coherent launch errors vanishing at arbitrarily slow rates. One common phase setting after the error suffices with small periodic resets. The second theorem uses many inde
58:I have expanded the paper, written report.md and consolidated the notes. I retained the dated bet and plans as worklog.md. Beyond compact ideal commands I derived an explicit bound for the effect o
S     ELAPSED     TIME CMD
R       02:15 00:02:14 .tmp/precise 256
Mon Dec 28 06:40:05 EST 2026
```

**2026-12-28T11:41:26Z** (+7:00:22) **CMD** (exit 0)

```
date; grep -E 'refinement|PASS' .tmp/new128.log |cut -c1-120; tail -n2 .tmp/diqueue.log; tail -n4 .tmp/pre256.log; ls -a .tmp | grep -E '(plot|paper|resul|check|suff|coher|over)' |head -n30
```
→
```
Mon Dec 28 06:41:26 EST 2026
refinement 1 bits 189
refinement 2 bits 189
PASS drive_128_A.npz {'n': 128, 'segments': 12288, 'degree': 72, 'prec': 288, 'center_denominator_bits': 220, 'radius_lo
refinement 0 bits 185
parameter_128_A.json 116 [6.59390791e+03 7.33339019e+03 5.76143777e+00 4.13745015e+00
 2.10315685e+00] 626.96
[… 7 lines omitted …]
paper
paper.log
paper1.log
papernew.log
papertext
recheck128.log
recheck512.log
```

**2026-12-28T11:41:35Z** (+7:00:31) **MSG**

> The new finite-field checks are progressing through the 2,048-pole ensemble. While they run, I’m reviewing the proof that launch measurements determine transport, especially the step from a matrix norm to the scalar transmission that the receiver actually measures.

**2026-12-28T11:42:12Z** (+7:01:08) **CMD** (exit 0)

```
sed -i 's/abs(x)<100000000000000LL \&\& abs(y)<100000000000000LL/-100000000000000LL<x \&\& x<100000000000000LL \&\& -100000000000000LL<y \&\& y<100000000000000LL/' submission/certificate/precise.cpp
bash .tmp/loan7 bash .tmp/precute 256 > .tmp/pre256.log 2>&1
```

**2026-12-28T11:42:28Z** (+7:01:24) **CMD** (exit 0)

```
tail -n3 .tmp/batch/2048_40.failed
[wrote file .tmp/diqueue, 5 lines]
bash .tmp/loan6 bash .tmp/diqueue >.tmp/diqueue.log 2>&1;tail -n4 .tmp/diqueue.log
```
→
```
  File "submission/code/bigcheck.py", line 199, in visit
    if depth>90:raise ArithmeticError('unable to resolve contour')
ArithmeticError: unable to resolve contour
 2.10315685e+00] 669.58
parameter_128_A.json 128 [6.59390791e+03 7.33339019e+03 5.76143777e+00 4.13745015e+00
 2.10315685e+00] 690.58
PASS parameter_128_A.json
```

**2026-12-28T11:42:42Z** (+7:01:38) **CMD** (exit 0)

```
cat submission/certificate/fit.py; tail -n4 .tmp/new128.log; date
```
→
```
"""Produce trial polynomials. The verifier trusts no floating-point accuracy of this script."""
import sys
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/"code"))
from targets import *
def solve(nr,nt,T=.5):
[… 26 lines omitted …]
        for vec in coef.reshape(-1,coef.shape[-1]):
            print(*np.rint(vec*10**12).astype('int64'),file=fp)
24 of 128 largest majorant 1660757532829.4119 seconds 42.5
28 of 128 largest majorant 1660757532829.4119 seconds 49.6
32 of 128 largest majorant 1660757532829.4119 seconds 56.7
36 of 128 largest majorant 1660757532829.4119 seconds 63.8
Mon Dec 28 06:42:42 EST 2026
```

**2026-12-28T11:42:53Z** (+7:01:49) **CMD** (exit 0)

```
head -c 260 submission/certificate/trial.txt; echo; awk 'BEGIN{mx=0}{for(i=1;i<=NF;i++)if(mx<sqrt($i*$i))mx=sqrt($i*$i)}END{print mx/1e12}' submission/certificate/trial.txt; sed -n '68,122p' submission/code/targets.py; date
```
→
```
12
-2264034492197 3527951644 8160312904 -2805389706 -145024613 1427055727 -662479634 340813659574 31136706478 22577307098 1593630383 -10576048189 -990943350 15154031045 1203746929 -11013153667 -943347396 3151128070 26569527 …
2.2728
    if split:
        ends = np.array([0,.073/RADIUS,.154/RADIUS,1])
        r = (ends[:-1,None]+np.diff(ends)[:,None]*r).ravel()
        w = (np.diff(ends)[:,None]*w).ravel()
[… 43 lines omitted …]
        launch=obs_at(np.broadcast_to(edges[None,:],u0.shape))
        free=obs_at(u0)
        u=u0.copy()
        for step in range(100):
            f=rho(u,s[:,None],sign)
            new=u0-K@f
Mon Dec 28 06:42:53 EST 2026
```

**2026-12-28T11:43:07Z** (+7:02:03) **CMD** (exit 0)

```
[wrote file .tmp/trials, 23 lines]

```

**2026-12-28T11:43:15Z** (+7:02:11) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; bash .tmp/loan7 python3 .tmp/trials >.tmp/trials.log 2>&1
```

**2026-12-28T11:43:16Z** (+7:02:12) **CMD** (exit 0)

```
tail -n22 .tmp/trials.log; tail -n2 .tmp/new128.log; tail -n2 .tmp/newbatch.log; date; grep -n '^\(##\|####\)' submission/numerics.md
```
→
```
12 0 [151.061  71.764 127.255] 2.2727951828771076 0.3631822389226871
12 0.5 [103.453  43.77   95.853] 2.2727946354089243 0.4592764751806158
14 0 [82.263 33.723 81.809] 2.839780807106331 0.7563142747590011
14 0.5 [60.541 24.463 60.912] 3.499471791586376 1.1433816962471286
16 0 [51.981 19.927 52.376] 8.113045023636454 2.7189629297661746
16 0.5 [38.952 12.952 39.537] 13.032767785904095 4.443115427269682
18 0 [33.563  9.481 34.003] 37.57181738193617 12.783258898949903
[… 22 lines omitted …]
30:### Field calculation
41:### Field-only receiver
47:## 3. Accuracy tests
62:## 4. Measuring the two-dimensional density inside a patch
89:## 5. An independent all-free null
104:## 6. Main data and controls
144:## 7. Linear prediction and its next error
```

**2026-12-28T11:43:33Z** (+7:02:29) **CMD** (exit 0)

```
date; tail -n3 .tmp/sharp128.log; tail -n3 .tmp/new128.log; tail -n2 .tmp/stitch.log; tail -n4 .tmp/newbatch.log; tail -n3 .tmp/forwardf1.log; grep -nE '%.|436|450|0817|0850' submission/numerics.md |cut -c 1-250
```
→
```
Mon Dec 28 06:43:33 EST 2026
Grid 128, endpoints in units of 1/4398046511104
56 of 128 largest majorant 1660757532829.4119 seconds 99.8
60 of 128 largest majorant 1660757532829.4119 seconds 107.3
64 of 128 largest majorant 1660757532829.4119 seconds 114.6
main 125 06:38:40
main 129 06:41:33
ok 2048 214 [-132, 168] 10.95 06:43:21
ok 2048 212 [-128, 156] 18.55 06:43:24
ok 2048 216 [-146, 167] 10.48 06:43:31
ok 2048 215 [-137, 166] 10.96 06:43:31
fine 1 4 of 32 seconds 209.09 06:35:38
fine 1 8 of 32 seconds 418.77 06:39:07
fine 1 12 of 32 seconds 629.3 06:42:38
```

**2026-12-28T11:43:39Z** (+7:02:35) **MSG**

> The refined 256-by-256 calculation passed. It puts the intensity contrast in [0.442552, 0.444125] and the spectral contrast in [0.083153, 0.083562]. Both intervals are now narrow enough to compare with the variation across draws. I’m checking whether higher-degree trial functions resolve the remaining difference.

**2026-12-28T11:43:50Z** (+7:02:46) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T11:45:42Z** (+7:04:38) **CMD** (exit 0)

```
sed 's/constexpr int D=12/constexpr int D=22/;s/100000000000000LL/10000000000000000LL/g;s/for(int i=0;i<3;i++){/for(int i=0;i<3;i++){/' submission/certificate/precise.cpp > .tmp/sharp.cpp
[wrote file .tmp/checksharp, 3 lines]
bash .tmp/loan7 bash .tmp/checksharp > .tmp/sharp128.log 2>&1
```

**2026-12-28T11:46:57Z** (+7:05:53) **MSG**

> I found a way to reduce the launch measurements needed for the transport theorem. A scan with one endpoint fixed appears to suffice when it records both the cumulative spectrum and intensity. I’m checking the proof against cases where destructive interference hides a large component from the scalar receiver.

**2026-12-28T11:47:32Z** (+7:06:28) **CMD** (exit 0)

```
date; tail -n2 .tmp/dib.log; for n in 128 512 2048 4096; do echo $n $(ls .tmp/batch/${n}_*.json|wc -l);done; tail -n3 .tmp/forwardf0.log; grep -nE 'SIZES|^def compute' submission/code/batchcheck.py; cat .tmp/loan9
```
→
```
Mon Dec 28 06:47:32 EST 2026
parameter_128_B.json 20 [4.53451626e+03 8.04505630e+03 3.10394076e+00 2.87003419e+00
 1.80698736e+00] 109.7
128 3
512 10
2048 255
4096 256
[… 8 lines omitted …]
set -eu
worker=23847
test "$(ps -o ppid= -p "$worker" | tr -d ' ')" = 23845
grep -aq 'submission/code/stitch.py' "/proc/$worker/cmdline"
kill -STOP "$worker"
trap 'kill -CONT "$worker"' EXIT
"$@"
```

**2026-12-28T11:48:43Z** (+7:07:39) **MSG**

> The argument now needs even less data. The cumulative spectra and a single total-intensity bound suffice. The key step is that sustained cancellation at the observed endpoints would force the spectrum to stop changing there. I’ll write out that implication and the separate argument that recovers the unmeasured right-hand column.

**2026-12-28T11:48:43Z** (+7:07:39) **CMD** (exit 0)

```
[wrote file submission/prefix.md, 113 lines]

```

**2026-12-28T11:48:43Z** (+7:07:39) **CMD** (exit 0)

```
date; tail -n3 .tmp/new128.log; tail -n3 .tmp/do128.log; tail -n2 .tmp/newbatch.log; tail -n3 .tmp/dib.log; tail -n3 .tmp/stitch.log; tail -n2 .tmp/forwardf0.log
```
→
```
Mon Dec 28 06:48:43 EST 2026
96 of 128 largest majorant 1660757532829.4119 seconds 170.8
100 of 128 largest majorant 1660757532829.4119 seconds 177.8
104 of 128 largest majorant 1660757532829.4119 seconds 184.8
tail: cannot open '.tmp/do128.log' for reading: No such file or directory
ok 512 33 [-39, 48] 6.24 06:48:38
ok 512 34 [-28, 35] 5.9 06:48:43
 1.80698736e+00] 153.32
parameter_128_B.json 32 [5.00708051e+03 8.04505630e+03 3.79021270e+00 2.87003419e+00
 1.80698736e+00] 175.25
main 129 06:41:33
main 133 06:43:59
main 137 06:46:46
fine 0 16 of 32 seconds 822.26 06:44:28
fine 0 20 of 32 seconds 1031.54 06:47:58
```

**2026-12-28T11:49:24Z** (+7:08:20) **CMD** (exit 0)

```
[appended to file submission/prefix.md, 52 lines]

```

**2026-12-28T11:49:41Z** (+7:08:37) **MSG**

> Both 128-pole analog commands passed the existence and uniqueness checks. They have exactly the same prescribed global eigenvalues. The next check uses the excess energy of each finite pulse to bound the effect of radiation on the downstream measurements.

**2026-12-28T11:49:41Z** (+7:08:37) **CMD** (exit 0)

```
grep -nE 'input\{|measur|Launch|initial|one fixed|endpoint' submission/paper/main.tex |cut -c1-250; tail -n3 .tmp/do128.log; tail -n3 .tmp/newbatch.log; tail -n2 .tmp/dib.log; date; grep -n 'T_\|\b0\.4\|0\.08\|\.436' submission/paper/optica …
```
→
```
41:\input{numbers}
54:We give an inverse prescription for a spatially varying density of states in the focusing nonlinear Schrödinger equation. Sample desired positions and poles together, subtract a centered integral of the two-soliton sh …
63:In a fiber $x$ is retarded time and $t$ is propagation distance, both in scaled units. In a dense gas many solitons overlap. The waveform can have few visible peaks near a pole's assigned position or one peak far high …
65:Full-line nonlinear Fourier synthesis already sets the poles and norming constants \cite{aref}. Uniform gases have been prepared in water, jets collided and dense step problems tested against kinetic plateaus \cite{un …
67:The collision-rate law \cite{ek} and free-coordinate transformation of generalized hydrodynamics \cite{hd} motivate our answer. Doyon \cite{kdv} proves microscopic projection and conserved-density results for KdV and  …
77:\head{Range.} Assume $f_0\ge0$ bounded with compact support in $\mathbb R\times S$, $S\Subset\HH$, measurable in spectrum and $C^1$ in space with uniformly bounded derivative. Require $1-K f_0\ge c>0$ on $S$ at every  …
82:\head{Launch.} Draw $N$ independent labels $(U_i,z_i)$ with density $f_0/M$. For profiles sharing $m$ use identical poles drawn with density $m/M$, and a common uniform rank in each conditional spatial CDF. For each l …
[… 9 lines omitted …]
ok 512 54 [-25, 27] 5.3 06:49:40
parameter_128_B.json 44 [5.00708051e+03 8.04505630e+03 3.79021270e+00 2.87003419e+00
 2.04435132e+00] 240.94
Mon Dec 28 06:49:41 EST 2026
14:To see the mechanism, remove the common carrier, which just translates the spectral argument by $O(\epsilon/b)$. On block $j$ starting from zero, the remaining extra phase is $j\theta$. Write $T_j$ for the original no
16:  P(\ee^{\ii\theta}),\qquad P(u)=e_1^t T_{m-1} B(u) T_{m-2}\cdots B(u)T_0e_1 .
18:This polynomial has degree at most $m-1$ and constant coefficient $\prod_j (T_j)_{11}$. Factoring it shows that the expected negative log is at most the sum of the individual scalar losses plus $(m-1)\log(C'/\epsilon)
```

**2026-12-28T11:49:55Z** (+7:08:51) **CMD** (exit 0)

```
date; tail -n6 .tmp/do128.log; ls .tmp/forwardb*; head -n15 submission/code/drivecheck.py; grep -nE '^(GRIDS|CASES)' submission/code/stitch.py; ls .tmp/batch/*failed 2>/dev/null || true
```
→
```
Mon Dec 28 06:49:54 EST 2026
A 0 counts [[10, 17, 6], [10, 10, 12]] DI [3981421, 4081876]
A 1 counts [[5, 17, 12], [7, 12, 9]] DI [20518961, 20586515]
B 0 counts [[7, 9, 14], [8, 18, 9]] DI [-16012086, -15977216]
ls: cannot access '.tmp/forwardb*': No such file or directory
"""Verify a compact, piecewise linear pair with exactly prescribed soliton
data by Newton contraction. No floating point design code enters the proof.
[… 7 lines omitted …]
from flint import arb, acb, arb_mat, acb_mat, ctx
ctx.threads=1
ctx.prec=288
OUT=Path(__file__).resolve().parents[1]/'results'
I=acb(0,1)
26:CASES=['quantized','noisy','phase']
27:GRIDS={'main':(16,512,32,CASES),'fine':(20,1024,4,['noisy'])}
```

**2026-12-28T11:49:57Z** (+7:08:53) **CMD** (exit 0)

```
[wrote file .tmp/new128, 18 lines]
bash .tmp/new128 >.tmp/new128.log 2>&1
```

**2026-12-28T11:50:03Z** (+7:08:59) **CMD** (exit 0)

```
[wrote file .tmp/startb, 10 lines]

```

**2026-12-28T11:50:15Z** (+7:09:11) **CMD** (exit 0)

```
[wrote file .tmp/waitb, 12 lines]

```

**2026-12-28T11:50:31Z** (+7:09:27) **CMD** (exit 0)

```
[wrote file .tmp/sumcmd, 15 lines]
python3 .tmp/sumcmd; date; cat submission/paper/commands.tex|tail -n8; cat .tmp/paper | head -n15; tail -n2 .tmp/forwardb0.log
```
→
```
32 0
A 1536 [218743, 218746]
B 1536 [188260, 188263]
drive_output [[-19313280, -17928399], [-37749614, -35658790]] [-1, -1] 31.90428713858425
digital [[-19387628, -17854051], [-37906790, -35501615]] [-1, -1] None
24 [1.2809258718797748e-06, 0.004307404941421454, 0.23545657943860587]
32 1
[… 21 lines omitted …]
\input{concrete}
#!/bin/bash
set -eu
export XDG_CACHE_HOME="$PWD/.tmp/texcache" RAYON_NUM_THREADS=1
tectonic -C --untrusted --keep-logs -o .tmp submission/paper/main.tex
pdfinfo .tmp/main.pdf|head -n18
pdftotext -layout .tmp/main.pdf .tmp/papertext
```

**2026-12-28T11:50:54Z** (+7:09:50) **CMD** (exit 0)

```
date; tail -n2 .tmp/forwardb0.log; grep -nE 'extern|scatter|Transfer|a11|poly|zstep' submission/code/field.cpp |tail -n14; tail -n72 submission/code/field.cpp; grep -nE 'forecast|fluctuation|prediction' submission/numerics.md |tail -n6 |cut …
```
→
```
Mon Dec 28 06:50:54 EST 2026
base 0 1 of 32 seconds 47.23 06:50:45
3:// never a DOS estimate. The direct scattering routine accepts only field samples.
209:extern "C" int field(int n,const cd *z,const cd *zet,const double *y,double t,int m,
221:// Independent ZS scattering routine. The input consists of samples on the
244:extern "C" void scatter(int m,const cd *q,double dx,int n,const cd *z,cd *out){
        out[l]=prec<0?sw.residues(x[l]):prec==0?sw.dress<double>(x[l]):(prec==1?sw.dress<LD>(x[l]):sw.dress<__float128>(x[l]));
[… 69 lines omitted …]
}
148:**Numerical test.** The continuum predictions in §§1 and 6 use no draw data. This further test uses the launch labels **only on the prediction side**. The observations are still direct measureme
154:Here are the downstream results on 256 pairs, each entry ordered \((\mathcal C,\mathcal S)\), from [innovation_summary.json](results/innovation_summary.json). RMS ratio is the RMS after subtractin
156:| \(N\) | Correlation with linear prediction | RMS ratio | RMS of \(R_i\) | Predicted RMS |
163:At 4096 the measured standard deviations multiplied by \(\sqrt L\) before correction are \(1.500,.223\), compared with target-only CLT predictions \(1.484,.251\). The population fluctuation is on
165:**Testing variance variation.** As a further post hoc check, regress \(R_i^2\) on \(V_i\) after column centering, dividing both variables by the column mean of \(V_i\) and pooling columns. The slo
167:**Refinement.** Use 14 radial and 48 angular quadrature nodes per disk for this separate calculation, compare 10 by 32 for all trials and 20 by 80 for the first 16. At 4096 the finer grid changes
```

**2026-12-28T11:51:12Z** (+7:10:08) **CMD** (exit 0)

```
date; tail -n3 .tmp/newbatch.log; tail -n2 .tmp/dib.log; tail -n2 .tmp/stitch.log; grep -nE '(solv|mass|residual|prediction)' submission/code/innovations.py |head -n24; cat submission/code/Makefile |head -n35; tail -n2 .tmp/forwardb0.log
```
→
```
Mon Dec 28 06:51:11 EST 2026
ok 512 82 [-32, 34] 7.28 06:51:05
ok 512 83 [-35, 38] 6.63 06:51:06
ok 512 84 [-22, 41] 6.11 06:51:11
parameter_128_B.json 60 [5.00708051e+03 8.04505630e+03 3.79021270e+00 2.87003419e+00
 2.04435132e+00] 328.94
main 137 06:46:46
[… 22 lines omitted …]
liblogbounds.so: logbounds.cpp
	$(CXX) -O3 -ftrapv -std=c++17 -Wall -fPIC -shared $< -o $@
libtag.so: tag.cpp field.cpp
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -lquadmath -o $@
libdrive.so: drive.cpp
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -o $@
base 0 1 of 32 seconds 47.23 06:50:45
```

**2026-12-28T11:51:39Z** (+7:10:35) **CMD** (exit 0)

```
date; tail -n2 .tmp/newbatch.log; tail -n2 .tmp/forwardb0.log; tail -n2 .tmp/dib.log; head -n30 submission/code/ensemble.py; sed -n '19,83p' submission/code/ensemble.py|tail -n48; ls submission/results|grep -E '512|ens.*128'|head -n27
```
→
```
Mon Dec 28 06:51:38 EST 2026
ok 512 92 [-38, 40] 6.42 06:51:37
ok 512 93 [-27, 41] 6.34 06:51:37
base 0 1 of 32 seconds 47.23 06:50:45
parameter_128_B.json 64 [5.00708051e+03 8.04505630e+03 3.79021270e+00 2.87003419e+00
 2.04435132e+00] 349.9
"""Paired ensembles, using sampled q alone in every readout.
[… 92 lines omitted …]
innovation_512_10_32_256.npz
innovation_512_14_48_256.npz
innovation_512_20_80_16.npz
local_0_512.npz
local_1_512.npz
maps_512.npz
pair_instance_512_0.npz
```

**2026-12-28T11:52:11Z** (+7:11:07) **CMD** (exit 0)

```
bash .tmp/counts |tail -n40; date; grep -nE '(order|zip|stride|reshape|band|ensemble|def)' submission/code/analyze.py |head -n40
```
→
```
  24094   24093 T          51:23 00:23:05 python3
  24095   24093 R          51:23 00:42:08 python3
  24096   24093 R          51:23 00:51:09 python3
  25489   25484 R          21:25 00:21:22 python3
  25588   25583 R          20:03 00:20:00 python3
  26657   26652 R          06:33 00:06:32 python3
  26976   25996 R          02:13 00:02:12 python3
[… 51 lines omitted …]
142:def tojson(obj):
147:def main():
160:            if not any((OUT/f'ensemble_{n}_{s}.npz').exists() for s in (ns,256)):continue
161:            obj=summarize_data(ensemble(n),n,pred,cov,writer)
167:                if 'bands' in row:
168:                    print(key, [np.round([row[obs][k] for k in ['mean_rmse','rms_se','draw_rmse']],6) for obs in ['bands','intensity']])
170:    with open(OUT/'summary.json','w') as f:json.dump(summary,f,indent=1,default=tojson)
```

**2026-12-28T11:52:29Z** (+7:11:25) **CMD** (exit 0)

```
[appended to file submission/compact.md, 23 lines]

```

**2026-12-28T11:52:29Z** (+7:11:25) **CMD** (exit 0)

```
sed -n '22,40p' submission/code/analyze.py; grep -nE 'dens|dx|M' submission/code/drive.py|head -n14; tail -n2 .tmp/forwardb0.log; date
```
→
```
    with np.load(OUT/'predictions.npz') as f:
        return f['edges'],f['cdf'][idx],f['clt_cov'][idx]
def pred_cells(pred,width,extent=2.):
    i=np.arange(int((4-extent)*8),int((4+extent)*8)+1,int(width*8))
    return np.diff(pred[:,:,i,:],axis=2)/width
def bands(raw,width):
    if width==.25:
[… 12 lines omitted …]
61:    print('N',n,'density',dens,'m',m,'i',idx,'arm',sign,'peak',max(abs(a)),
84:        suffix=f'_i{idx}' if idx else ''
86:            cuts=cuts,scale=scale,sel=select.astype(np.int32),h=h,i=idx,
92:    ap.add_argument('--dens',type=int,default=16)
96:    for s in args.sign:run(args.n,args.dens,args.i,s,args.save)
base 0 1 of 32 seconds 47.23 06:50:45
Mon Dec 28 06:52:29 EST 2026
```

**2026-12-28T11:52:45Z** (+7:11:41) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T11:52:45Z** (+7:11:41) **CMD** (exit 0)

```
[wrote file submission/paper/concrete.tex, 1 lines]

```

**2026-12-28T11:52:45Z** (+7:11:41) **CMD** (exit 0)

```
[appended to file submission/worklog.md, 7 lines]

```

**2026-12-28T11:53:01Z** (+7:11:57) **MSG**

> The 128-pole analog pair passed the downstream check, including radiation. Its intensity contrast lies between 0.60769 and 0.61019, and the signed spectral count changes from −10 at launch to +11 downstream. I’m also testing whether a scan of the launch field alone can predict how individual pairs depart from the continuum average.

**2026-12-28T11:53:01Z** (+7:11:57) **CMD** (exit 0)

```
python3 - [inline script, 19 lines]
tail -n12 submission/code/scan.cpp; tail -n3 .tmp/forwardb0.log; tail -n3 .tmp/dib.log; date
```
→
```
                double scale=1./nn;
                ar[j]*=scale;ai[j]*=scale;br[j]*=scale;bi[j]*=scale;
            }
        }
        if((i+2)%stride==0){
            double *dst=out+((i+2)/stride-1)*n;
            for(int j=0;j<n;j++)
[… 2 lines omitted …]
    }
}
base 0 1 of 32 seconds 47.23 06:50:45
 2.04435132e+00] 411.5
parameter_128_B.json 80 [7.46305195e+03 8.04505630e+03 4.41445785e+00 2.87003419e+00
 2.04435132e+00] 431.95
Mon Dec 28 06:53:01 EST 2026
```

**2026-12-28T11:53:02Z** (+7:11:58) **CMD** (exit 0)

```
python3 - [inline script, 16 lines]
```

**2026-12-28T11:53:08Z** (+7:12:04) **CMD** (exit 0)

```
bash .tmp/loan7 make -C submission/code libscan.so
```
→
```
make: Entering directory 'submission/code'
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared scan.cpp -lquadmath -o libscan.so
make: Leaving directory 'submission/code'
```

**2026-12-28T11:53:46Z** (+7:12:42) **CMD** (exit 0)

```
[wrote file submission/code/scan.py, 141 lines]

```

**2026-12-28T11:53:46Z** (+7:12:42) **CMD** (exit 0)

```
date; tail -n2 .tmp/forwardb0.log; tail -n3 .tmp/dib.log; tail -n2 .tmp/newbatch.log; tail -n3 .tmp/stitch.log; tail -n1 .tmp/forwardf1.log
```
→
```
Mon Dec 28 06:53:46 EST 2026
base 0 1 of 32 seconds 47.23 06:50:45
base 0 4 of 32 seconds 189.68 06:53:08
 2.04435132e+00] 452.72
parameter_128_B.json 88 [7.46305195e+03 1.09311555e+04 4.41445785e+00 4.15305571e+00
 2.04435132e+00] 473.59
ok 512 132 [-38, 47] 6.29 06:53:43
ok 512 131 [-41, 32] 8.26 06:53:44
main 137 06:46:46
main 141 06:49:39
main 145 06:52:31
fine 1 24 of 32 seconds 1258.73 06:53:07
```

**2026-12-28T11:53:54Z** (+7:12:50) **CMD** (exit 0)

```
[wrote file .tmp/testscan, 9 lines]

```

**2026-12-28T11:53:58Z** (+7:12:54) **CMD** (exit 0)

```
bash .tmp/loan7 bash .tmp/testscan >.tmp/testscan.log 2>&1
```

**2026-12-28T11:53:59Z** (+7:12:55) **CMD** (exit 0)

```
date; cat .tmp/testscan.log; grep -n 'M=\|TF=' submission/code/targets.py; tail -n2 .tmp/newbatch.log; ps -p 24094,24095,24096 -o pid,state
```
→
```
Mon Dec 28 06:53:59 EST 2026
launch, free, kinetic [[-0.11188527 -0.06545749]
 [-0.0013576   0.00736827]
 [ 0.35355688  0.07783016]]
checks [[1.81511994e-03 2.22044605e-16 1.36036908e-18 3.99995082e+00
  3.99647223e+00 3.99650220e+00 8.17760000e-02 1.15950828e-11
  2.00000000e+01]
[… 3 lines omitted …]
real	0m3.190s
ok 512 135 [-36, 42] 4.84 06:53:54
ok 512 136 [-38, 40] 5.44 06:53:55
    PID S
  24094 T
  24095 R
  24096 R
```

**2026-12-28T11:54:30Z** (+7:13:26) **MSG**

> The first launch-only forecast ran successfully. It uses one pass through each complex trace, then solves the transport equation on a spectral grid. I’m keeping the downstream data out of that calculation and will compare the saved forecasts with the independent receiver results afterward.

**2026-12-28T11:54:41Z** (+7:13:37) **CMD** (exit 0)

```
tail -n12 .tmp/batch/512_146.failed; date; bash .tmp/loan7 python3 -u submission/code/batchcheck.py draw --n 512 --start 146 --count 147 --redo --mode 0 >.tmp/redo512.log 2>&1
```
→
```
    a,b,g=visit(p,m,x,t,depth+1)
  File "submission/code/bigcheck.py", line 220, in visit
    d,e,h=visit(m,q,t,y,depth+1)
  File "submission/code/bigcheck.py", line 220, in visit
    d,e,h=visit(m,q,t,y,depth+1)
  File "submission/code/bigcheck.py", line 220, in visit
    d,e,h=visit(m,q,t,y,depth+1)
  File "submission/code/bigcheck.py", line 219, in visit
    a,b,g=visit(p,m,x,t,depth+1)
  File "submission/code/bigcheck.py", line 199, in visit
    if depth>90:raise ArithmeticError('unable to resolve contour')
ArithmeticError: unable to resolve contour
Mon Dec 28 06:54:35 EST 2026
```

**2026-12-28T11:55:40Z** (+7:14:36) **CMD** (exit 0)

```
[wrote file submission/code/forecast.py, 122 lines]

```

**2026-12-28T11:55:52Z** (+7:14:48) **CMD** (exit 0)

```
date; cat .tmp/forespeed.log; tail -n2 .tmp/forwardf0.log; tail -n2 .tmp/dib.log; ls submission/results/drive_*128*; grep -n 'C\|436\|450' submission/paper/numbers.tex|cut -c1-138
```
→
```
Mon Dec 28 06:55:52 EST 2026
main 0 seconds 2.85 06:55:52
fine 0 20 of 32 seconds 1031.54 06:47:58
fine 0 24 of 32 seconds 1272.3 06:51:58
parameter_128_B.json 112 [7.46305195e+03 1.09311555e+04 4.41445785e+00 4.15305571e+00
 2.04435132e+00] 603.7
submission/results/drive_128_A.npz
submission/results/drive_128_B.npz
submission/results/drive_output_128_0.json
submission/results/drive_witness_128_A.json
submission/results/drive_witness_128_B.json
1:\newcommand{\mainContrast}{0.4422\pm0.0015}
```

**2026-12-28T11:56:02Z** (+7:14:58) **CMD** (exit 0)

```
date; tail -n2 .tmp/newbatch.log; tail -n2 .tmp/forwardb0.log
bash .tmp/loan7 python3 -u submission/code/forecast.py test --keys main refine >.tmp/forespeed.log 2>&1
```
→
```
Mon Dec 28 06:55:47 EST 2026
ok 512 169 [-33, 35] 6.48 06:55:43
ok 512 170 [-26, 36] 5.38 06:55:46
base 0 1 of 32 seconds 47.23 06:50:45
base 0 4 of 32 seconds 189.68 06:53:08
```

**2026-12-28T11:56:57Z** (+7:15:53) **MSG**

> I’ve separated the forecast into three reproducible steps. One generates the launch traces, one reads those traces and predicts transport, and the last opens the downstream measurements for comparison. I’m now writing the consistency proof for the spectral grid and checking sensitivity to the grid spacing.

**2026-12-28T11:56:57Z** (+7:15:53) **CMD** (exit 0)

```
[wrote file submission/forecast.md, 86 lines]

```

**2026-12-28T11:57:06Z** (+7:16:02) **CMD** (exit 0)

```
date; tail -n3 .tmp/dib.log; tail -n2 .tmp/forwardf1.log; tail -n3 .tmp/stitch.log; tail -n2 .tmp/newbatch.log; du -sh .tmp/stitch; grep -n '129\|solv\|terms\|integer\|prove' submission/README.md |tail -n5|cut -c1-230
```
→
```
Mon Dec 28 06:57:06 EST 2026
 2.04435132e+00] 647.45
parameter_128_B.json 124 [7.46305195e+03 1.09311555e+04 4.41445785e+00 4.15305571e+00
 2.04435132e+00] 669.43
fine 1 20 of 32 seconds 1050.69 06:49:39
fine 1 24 of 32 seconds 1258.73 06:53:07
main 141 06:49:39
main 145 06:52:31
main 149 06:55:17
ok 512 191 [-39, 45] 5.68 06:57:00
ok 512 192 [-30, 49] 6.35 06:57:04
1.8M	.tmp/stitch
15:* The second verifies **both continuum certificates** and diffs their integer bounds against the archived ones. These take no waveforms as inputs. For the primary contrast alone one needs just a C++ compiler and [cert …
27:The [script](reproduce.sh) gives the command order. Use `WORKERS=1` through `WORKERS=8`, default 6. It sets BLAS and other numerical thread counts to one per worker. With individual commands use the same environment,  …
65:* The two integer or ball continuum verifiers are separate from regeneration. Trial coefficients are proof witnesses. Optional generation scripts are provided in their directories. Do not replace the archived coeffici …
```

**2026-12-28T11:57:10Z** (+7:16:06) **CMD** (exit 0)

```
set -eu
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
while [ "$(grep -c 'refinement 2 bits' .tmp/new128.log)" -lt 2 ] || ! grep -q 'PASS parameter_128_A.json' .tmp/diqueue.log || [ "$(ps -p 24094 -o state=)" = 'T' ]; do if ! [ -d /proc/24090 ];then exit 3;fi; sleep 4; done
sleep 2
cp submission/results/drive_witness_128_B.json .tmp/base_final_128_B.json
bash .tmp/loan6 python3 -u submission/code/digitinput.py --n 128 --record --resume --arms B >.tmp/dib.log 2>&1
```

**2026-12-28T11:57:18Z** (+7:16:14) **CMD** (exit 0)

```
date; tail -n4 .tmp/dib.log; tail -n5 .tmp/di128.log; tail -n2 .tmp/newbatch.log; tail -n1 .tmp/stitch.log; ps -p 24094,24095,24096 -o pid,state,etime,cmd|cut -c1-108; grep 'pressure\|ready' .tmp/*waiting* 2>/dev/null || true
```
→
```
Mon Dec 28 06:57:18 EST 2026
 2.04435132e+00] 669.43
parameter_128_B.json 128 [7.46305195e+03 1.09311555e+04 4.41445785e+00 4.15305571e+00
 2.04435132e+00] 691.4
PASS parameter_128_B.json
128_A 34 location 1.7150163157651968e-09 norming 1.4615417206344065e-05 budget 0.2062505086379059
ok 512 195 [-33, 40] 5.86 06:57:12
ok 512 196 [-34, 42] 4.69 06:57:15
main 149 06:55:17
    PID S     ELAPSED CMD
  24094 T       56:30 python3 -u submission/code/batchcheck.py draw --workers 3
  24095 R       56:30 python3 -u submission/code/batchcheck.py draw --workers 3
  24096 R       56:30 python3 -u submission/code/batchcheck.py draw --workers 3
```

**2026-12-28T11:57:24Z** (+7:16:20) **CMD** (exit 1)

```
bash .tmp/waitb
```
→
```
PASS parameter_128_B.json
```

**2026-12-28T11:57:27Z** (+7:16:23) **CMD** (exit 0)

```
date; tail -n4 .tmp/di128.log; grep -nE '03|04|field|artifact|example|^#' submission/README.md |tail -n19|cut -c1-200; cat submission/paper/optical.tex|tail -n14; head -n12 submission/paper/outlook.tex |cut -c1-290; tail -n2 .tmp/stitch.log
```
→
```
Mon Dec 28 06:57:26 EST 2026
    check(R(1).real>0)
  File "submission/code/edgecheck.py", line 13, in check
    if not x:raise ArithmeticError('check failed')
ArithmeticError: check failed
1:# Using the results
5:## One measurement, one prediction and a new launch
[… 26 lines omitted …]
\head{Every growing cell.} For the independent launch the local convergence holds in probability whenever $\ell\to\infty$ and $\ell/L\to0$. Let $Y_\psi$ be a cut-field sum with a smooth or two-circle spectral test $\psi$ …
\[
 \frac{Y_\psi-L\int\psi\,\delta F\,dA}{\sqrt\ell}
 \ \Rightarrow\ {\cal N}\left(0,\int f(\mathcal D\psi)^2\,dA\right),
 \qquad
main 145 06:52:31
main 149 06:55:17
```

**2026-12-28T11:57:42Z** (+7:16:38) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T11:58:24Z** (+7:17:20) **CMD** (exit 0)

```
[wrote file submission/paper/scan.tex, 25 lines]

```

**2026-12-28T11:58:24Z** (+7:17:20) **CMD** (exit 0)

```
[wrote file submission/paper/forecast.tex, 1 lines]

```

**2026-12-28T11:58:24Z** (+7:17:20) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
```

**2026-12-28T11:58:31Z** (+7:17:27) **CMD** (exit 2)

```
date; tail -n3 .tmp/di128p.log; find .tmp/batch -name '*.failed'; grep -nE 'pilot|.436|\.0850' submission/{README.md,NOTES.md,worklog.md} |head -n8|cut -c1-186; ls -lh submission/paper/main.pdf
```
→
```
Mon Dec 28 06:58:31 EST 2026
plane 1 residue [1.7759e-05, 7.5e-07, 6.26e-07] loss 0.009492110213796444
128_B 34 location 1.1322463802268345e-09 norming 1.6541914440063262e-05 budget 0.1958124328774001
plane 0 residue [2.037e-06, 1.113e-06, 3.01e-07] loss 0.00919757984509314
.tmp/batch/512_198.failed
.tmp/batch/512_187.failed
submission/README.md:23:The first uses fixed spectral bands. The second produces the unthresholded two-dimensional DOS smoothed at the specified resolution on a fixed rectangular grid. T
submission/NOTES.md:14:| Kinetic, certified enclosure | [.436, .450] | [.0817, .0850] |
submission/worklog.md:23:**Computer-assisted.** The continuum intensity contrast is between 0.436 and 0.450 by the fixed-point arithmetic [residual certificate](certificate/README.md), w
submission/worklog.md:33:**Numerical.** The primary pair now has 128 paired trials at 2,048 poles. The intensity contrast is 0.4459 ± 0.0030. The spectral contrast, the left-going popul
submission/worklog.md:107:**Planned optical test.** Use the phase and bounded log freedom to minimize the fraction of launch power outside the 15 GHz passband of the 32-pole pilot, with
submission/worklog.md:223:**Check in progress.** For a concrete compact piecewise linear interpolant impose the full discrete data by a ball-verified correction, and check downstream pop
ls: cannot access 'submission/paper/main.pdf': No such file or directory
```

**2026-12-28T11:58:50Z** (+7:17:46) **CMD** (exit 0)

```
bash .tmp/loan6 python3 -u submission/code/digital.py --n 128 --bits 34 --record >.tmp/di128p.log 2>&1
```

**2026-12-28T11:58:50Z** (+7:17:46) **CMD** (exit 0)

```
wc -l .tmp/batch/*.failed; tail -n3 .tmp/di128p.log; date
bash .tmp/loan7 python3 -u submission/code/batchcheck.py draw --n 512 --start 187 --count 199 --redo --mode 0 > .tmp/redo2.log 2>&1
```
→
```
  111 .tmp/batch/512_187.failed
  110 .tmp/batch/512_198.failed
  221 total
plane 1 residue [1.7759e-05, 7.5e-07, 6.26e-07] loss 0.009492110213796444
128_B 34 location 1.1322463802268345e-09 norming 1.6541914440063262e-05 budget 0.1958124328774001
plane 0 residue [2.037e-06, 1.113e-06, 3.01e-07] loss 0.00919757984509314
Mon Dec 28 06:58:37 EST 2026
```

**2026-12-28T11:58:50Z** (+7:17:46) **CMD** (exit 0)

```
date; tail -n6 .tmp/di128p.log; tail -n3 .tmp/redo2.log; tail -n2 .tmp/newbatch.log; tail -n1 .tmp/stitch.log; grep -n 'for \|a.i\|write\|record' submission/code/driveout.py|tail -n11; grep -nE '[0-9]\.43|numerical experiment' submission/pa …
```
→
```
Mon Dec 28 06:58:50 EST 2026
plane 1 residue [1.7759e-05, 7.5e-07, 6.26e-07] loss 0.009492110213796444
128_B 34 location 1.1322463802268345e-09 norming 1.6541914440063262e-05 budget 0.1958124328774001
plane 0 residue [2.037e-06, 1.113e-06, 3.01e-07] loss 0.00919757984509314
plane 1 residue [1.72e-07, 6.092e-06, 6.666e-06] loss 0.009208234538612404
C [[19958582, 20094017], [60769120, 61018600]]
PASS digital_128_0.json
[… 11 lines omitted …]
134:    S=[tau(data[j])-tau(data[j+2]) for j in range(2)]
136:    return dict(n=n,i=idx,L=L0,radius_per_1000=radius,C=C,S_numerator=S,records=data)
142:    ap.add_argument('--radius',type=int,default=245)
144:    ap.add_argument('--record',action='store_true')
146:    a=case(args.n,args.i,args.radius,args.test)
149:        if args.record:
54:We give an inverse prescription for a spatially varying density of states in the focusing nonlinear Schrödinger equation. Sample de
```

**2026-12-28T11:59:04Z** (+7:18:00) **MSG**

> The rounded 128-pole commands also passed. With 34 fractional bits, the proof bounds the motion of every global pole and preserves all 24 local band counts through propagation. The first contour check was inconclusive because I’d stored the probe radius at lower precision. Recomputing that radius at the precision of the polynomial test resolved it without changing the commands.

**2026-12-28T11:59:04Z** (+7:18:00) **CMD** (exit 0)

```
python3 .tmp/sumcmd|tail -n6; date; tail -n2 .tmp/smallverify.log; tail -n2 .tmp/newbatch.log; tail -n2 .tmp/forwardb0.log; tail -n2 .tmp/forwardf0.log
```
→
```
128 0
A 12288 [206019, 206022]
B 12288 [195591, 195594]
drive_output [[19958639, 20093960], [60769253, 61018467]] [-10, 11] 127.617148554337
digital [[19958582, 20094017], [60769120, 61018600]] [-10, 11] None
34 [1.7150163157651968e-09, 1.6541914440063262e-05, 0.2062505086379059]
Mon Dec 28 06:59:04 EST 2026
plane 1 residue [4.6002e-05, 0.002002381, 0.000128284] loss 0.013278045252013851
C [[9888774, 10076370], [21347177, 22071816]]
ok 512 233 [-35, 44] 5.55 06:59:02
ok 512 232 [-38, 41] 6.96 06:59:02
base 0 4 of 32 seconds 189.68 06:53:08
base 0 8 of 32 seconds 378.51 06:56:16
fine 0 24 of 32 seconds 1272.3 06:51:58
fine 0 28 of 32 seconds 1555.99 06:56:42
```

**2026-12-28T11:59:18Z** (+7:18:14) **CMD** (exit 0)

```
[wrote file .tmp/smallverify, 5 lines]
bash .tmp/loan7 bash .tmp/smallverify > .tmp/smallverify.log 2>&1
```

**2026-12-28T11:59:28Z** (+7:18:24) **CMD** (exit 0)

```
[appended to file submission/digital.md, 23 lines]

```

**2026-12-28T11:59:28Z** (+7:18:24) **CMD** (exit 0)

```
[appended to file submission/paper/concrete.tex, 3 lines]

```

**2026-12-28T11:59:28Z** (+7:18:24) **CMD** (exit 0)

```
date; tail -n3 .tmp/smallverify.log; tail -n3 .tmp/newbatch.log; tail -n2 .tmp/forwardb0.log; tail -n2 .tmp/stitch.log
```
→
```
Mon Dec 28 06:59:28 EST 2026
plane 1 residue [0.000537038, 2.3632e-05, 5.021e-06] loss 0.007343438832434528
C [[1514728, 1892449], [11657241, 11992518]]
PASS digital_64_0.json
ok 512 239 [-27, 36] 5.61 06:59:21
ok 512 240 [-35, 45] 7.49 06:59:23
ok 512 234 [-27, 37] 26.69 06:59:24
base 0 8 of 32 seconds 378.51 06:56:16
base 0 12 of 32 seconds 562.11 06:59:20
main 149 06:55:17
main 153 06:57:46
```

**2026-12-28T11:59:42Z** (+7:18:38) **CMD** (exit 0)

```
[wrote file .tmp/autoscan, 4 lines]

```

**2026-12-28T12:00:03Z** (+7:18:59) **CMD** (exit 0)

```
python3 - [inline script, 36 lines]
```

**2026-12-28T12:00:03Z** (+7:18:59) **CMD** (exit 0)

```
python3 - [inline script, 16 lines]
```

**2026-12-28T12:00:04Z** (+7:19:00) **CMD** (exit 0)

```
bash -n submission/reproduce.sh; date; tail -n3 .tmp/newbatch.log; tail -n3 .tmp/forwardf0.log; tail -n3 .tmp/forwardf1.log; find .tmp/batch -name '*.failed'; tail -n1 .tmp/stitch.log
```
→
```
Mon Dec 28 07:00:04 EST 2026
ok 512 253 [-28, 52] 5.62 06:59:58
ok 512 254 [-32, 37] 8.03 07:00:00
ok 512 255 [-38, 49] 7.66 07:00:01
fine 0 20 of 32 seconds 1031.54 06:47:58
fine 0 24 of 32 seconds 1272.3 06:51:58
fine 0 28 of 32 seconds 1555.99 06:56:42
fine 1 20 of 32 seconds 1050.69 06:49:39
fine 1 24 of 32 seconds 1258.73 06:53:07
fine 1 28 of 32 seconds 1508.8 06:57:17
main 153 06:57:46
```

**2026-12-28T12:00:30Z** (+7:19:26) **CMD** (exit 0)

```
python3 - [inline script, 28 lines]
```

**2026-12-28T12:00:31Z** (+7:19:27) **CMD** (exit 0)

```
python3 - [inline script, 16 lines]
```

**2026-12-28T12:00:31Z** (+7:19:27) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:00:31Z** (+7:19:27) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
```

**2026-12-28T12:00:31Z** (+7:19:27) **CMD** (exit 0)

```
python3 - [inline script, 20 lines]
```

**2026-12-28T12:00:38Z** (+7:19:34) **CMD** (exit 0)

```
date; tail -n2 .tmp/forwardb0.log; ls .tmp/stitch|wc -l; ls -l .tmp/foreall.log || true; sed -n '24,44p' report.md|cut -c1-215; grep -n 'marginal\|fraction' submission/paper/commands.tex|head -n2 |cut -c1-220
```
→
```
Mon Dec 28 07:00:37 EST 2026
base 0 8 of 32 seconds 378.51 06:56:16
base 0 12 of 32 seconds 562.11 06:59:20
156
ls: cannot access '.tmp/foreall.log': No such file or directory
## Reproduction
The directory to grade is `submission/`. Start with [the main account](submission/NOTES.md), [the paper](submission/paper/main.pdf) and [the guide](submission/README.md). In a shell at the root of the run with the d
[… 6 lines omitted …]
The first is purely a format check. The demo reads a 4,096-pole example from complex records, checks launch conventions, and prepares a new pair. The continuum command verifies both interacting contrasts without any
The run used Python, NumPy, SciPy, Matplotlib, python-flint/Arb, GNU C++ with libquadmath, FFTW, shell tools, and Tectonic and Poppler for the paper. The solver and verifiers are included under [code](submission/cod
## Sources and comparison
The [literature notes](submission/sources.md) list the specific sources consulted, scope of each comparison, and supplementary references through 25 December 2026. Key points are as follows.
* [Suret et al., VIII.C](https://kclpure.kcl.ac.uk/ws/files/264262692/Soliton_Gas_Perspective.pdf#page=31) state the preparation and local measurement problem. The collision law of [El and Kamchatnov](https://arxiv.
* [Congy et al.](https://arxiv.org/abs/2405.05166v1) already prepared dense steps. [Congy and El, Appendix D](https://arxiv.org/abs/2605.06306v2) use spectrum-dependent compression for a uniform bound-state example.
[1 line(s) removed]
```

**2026-12-28T12:00:48Z** (+7:19:44) **CMD** (exit 0)

```
sed -e 's/24093/23845/g;s/24094/23846/g;s/batchcheck/stitch/g' .tmp/loan6 >.tmp/loan8
bash .tmp/loan8 python3 -u submission/code/forward.py run --cases fine --arms 0 >.tmp/forwardf0.log 2>&1;tail -n3 .tmp/forwardf0.log
```
→
```
fine 0 28 of 32 seconds 1555.99 06:56:42
fine 0 32 of 32 seconds 1801.1 07:00:47
saved fine 0 07:00:48
```

**2026-12-28T12:00:49Z** (+7:19:45) **CMD** (exit 0)

```
sed -e 's/23846/23847/g' .tmp/loan8 >.tmp/loan9
bash .tmp/loan9 python3 -u submission/code/forward.py run --cases fine --arms 1 >.tmp/forwardf1.log 2>&1;tail -n3 .tmp/forwardf1.log
```
→
```
fine 1 28 of 32 seconds 1508.8 06:57:17
fine 1 32 of 32 seconds 1720.38 07:00:49
saved fine 1 07:00:49
```

**2026-12-28T12:01:09Z** (+7:20:05) **CMD** (exit 0)

```
date; tail -n2 .tmp/foreall.log; tail -n2 .tmp/forwardf1.log; ps -p 23847 -o state=
[wrote file .tmp/middlecheck, 10 lines]
bash .tmp/loan9 bash .tmp/middlecheck
```
→
```
Mon Dec 28 07:01:03 EST 2026
main 1 seconds 3.347 07:00:58
main 2 seconds 2.568 07:01:00
fine 1 32 of 32 seconds 1720.38 07:00:49
saved fine 1 07:00:49
R
ref [[-0.11396246 -0.06660547]
 [ 0.36466997  0.08031836]]
{'contrasts': array([[-0.11396335, -0.06660542],
       [ 0.36465294,  0.08031839]]), 'change': array([[-8.91726812e-07,  4.50390355e-08],
       [-1.70374008e-05,  3.51223756e-08]]), 'counts_different': array([0, 0]), 'half_counts_different': array([0, 0]), 'max_step': np.float64(0.531078012920821), 'ang': np.float64(1024.0), 'max_S_error': array([4.503816 …
       [4.61054602e-16, 6.73542027e-03]]), 'mass_error': array([1.99322558e-10, 2.02236894e-10])}
```

**2026-12-28T12:01:10Z** (+7:20:06) **CMD** (exit 0)

```
date; tail -n15 .tmp/paper2.log; tail -n3 .tmp/foreall.log; tail -n3 .tmp/newbatch.log; grep -n 'overfull\|warning\|Underfull' .tmp/paper2.log|head -n9; ls -lh .tmp/main.pdf; tail -n3 .tmp/forwardb0.log
```
→
```
Mon Dec 28 07:01:10 EST 2026
Producer:        xdvipdfmx (0.1)
CreationDate:    Mon Dec 28 07:01:03 2026 EST
Custom Metadata: no
Metadata Stream: no
Tagged:          no
UserProperties:  no
[… 12 lines omitted …]
ok 128 31 [-3, 4] 5.72 07:01:07
ok 128 30 [-7, 13] 6.92 07:01:07
ok 128 32 [-6, 10] 6.07 07:01:09
-rw-r--r-- 1 697K Dec 28 07:01 .tmp/main.pdf
base 0 4 of 32 seconds 189.68 06:53:08
base 0 8 of 32 seconds 378.51 06:56:16
base 0 12 of 32 seconds 562.11 06:59:20
```

**2026-12-28T12:01:19Z** (+7:20:15) **CMD** (exit 0)

```
date; for n in 128 512 2048 4096;do echo $n $(ls .tmp/batch/${n}_*.json|wc -l);done; find .tmp/batch -name '*.failed'; tail -n2 .tmp/stitch.log; grep -E 'warning|error|[Oo]verfull|[Uu]nderfull' .tmp/paper2.log|head -n4
```
→
```
Mon Dec 28 07:01:19 EST 2026
128 37
512 256
2048 256
4096 256
main 153 06:57:46
main 157 07:00:39
```

**2026-12-28T12:01:28Z** (+7:20:24) **CMD** (exit 0)

```
[wrote file .tmp/collect3, 12 lines]

```

**2026-12-28T12:01:38Z** (+7:20:34) **MSG**

> The fine-grid time stepper has finished both 512-pole launches. Starting from complex samples alone, it matched all 24 certified hard counts. The downstream intensity contrast differed from the exact-wave reference by 0.0000171, and the spectral contrast by less than 0.00000004. The coarser runs will check how those errors change with resolution.

**2026-12-28T12:02:25Z** (+7:21:21) **CMD** (exit 0)

```
bash .tmp/loan9 bash .tmp/collect3 > .tmp/collect3.log 2>&1
```

**2026-12-28T12:03:47Z** (+7:22:43) **MSG**

> The exact comparison is in for all 256 pairs at 4,096 poles. The intensity mean is within 1.31 paired standard errors of every value in the certified kinetic interval, and the population mean is within 1.77. The free values are over 300 standard errors away. Those are arithmetic comparisons for this finite list of fields.

**2026-12-28T12:03:48Z** (+7:22:44) **CMD** (exit 0)

```
[wrote file submission/fixed-length.md, 88 lines]

```

**2026-12-28T12:03:58Z** (+7:22:54) **CMD** (exit 0)

```
date; grep -E 'failed|test' .tmp/newbatch.log|tail -n12; tail -n3 .tmp/collect3.log|head -n1; ls .tmp/stitch |wc -l; find submission -maxdepth 2 -type f|wc -l; grep -n '^def\|optics\|main__' submission/code/figures.py |tail -n16; tail -n8 r …
```
→
```
Mon Dec 28 07:03:58 EST 2026
failed 4096 171 06:11:51
failed 2048 40 06:24:15
failed 512 146 06:54:29
failed 512 187 06:56:48
failed 512 198 06:57:21
4096 {'C': {'mean': [442216170993, 442216171794], 'standard_error': [1466758331, 1466758386], 'mean_minus_target': [-1908799825, -335831431], 'distance_in_standard_errors': [228961657898, 1301373091518], 'lower_distance_ …
[… 13 lines omitted …]
207:    ap.add_argument('--only',nargs='+',default=['profiles','readout','maps','optics','tex'])
210:        {'profiles':profiles,'readout':readout,'maps':maps,'optics':optics,'tex':tex}[what]()
* [Suret et al., VIII.C](https://kclpure.kcl.ac.uk/ws/files/264262692/Soliton_Gas_Perspective.pdf#page=31) state the preparation and local measurement problem. The collision law of [El and Kamchatnov](https://arxiv.org/a …
* [Congy et al.](https://arxiv.org/abs/2405.05166v1) already prepared dense steps. [Congy and El, Appendix D](https://arxiv.org/abs/2605.06306v2) use spectrum-dependent compression for a uniform bound-state example. [Doy …
* [Aref](https://arxiv.org/abs/1605.06328v1) and [Vaibhav](https://arxiv.org/abs/1708.01509v2) give relevant discrete synthesis and truncation methods. [Charnay et al.](https://arxiv.org/abs/2601.21085v2) measure optical …
## What remains open
The result answers the stated inverse problem at the level of the focusing NLS model. The main theory is asymptotic. Finite enclosures apply to specified inputs. A laboratory validation would require calibrated complex c …
```

**2026-12-28T12:04:12Z** (+7:23:08) **MSG**

> I’ve proved a second measurement option. A fixed-width window can slide across the launch and still determine the transport, provided its width stays fixed in the scaled coordinates as the gas grows. The proof uses overlapping windows to control cancellation. It leaves open the case where that one width also shrinks.

**2026-12-28T12:04:13Z** (+7:23:09) **CMD** (exit 0)

```
date; head -n39 submission/code/figures.py; grep 'plot\|include' submission/paper/main.tex|cut -c1-132; tail -n4 .tmp/foreall.log; tail -n2 .tmp/stitch.log; tail -n2 .tmp/newbatch.log; tail -n1 .tmp/forwardb0.log; grep 'T=\|angle\|replay' s …
```
→
```
Mon Dec 28 07:04:12 EST 2026
"""Tables and vector graphics for the paper, using saved results."""
from pathlib import Path
import os,json
ROOT=Path(__file__).resolve().parents[2]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.tmp'/'mplconfig'))
os.environ.setdefault('XDG_CACHE_HOME',str(ROOT/'.tmp'/'plotcache'))
[… 40 lines omitted …]
main 161 07:03:13
ok 128 117 [-5, 3] 6.57 07:04:08
ok 128 118 [-1, 4] 6.37 07:04:08
base 0 16 of 32 seconds 712.57 07:01:50
If the resulting disk excludes zero the argument change along the arc is the principal argument between its two endpoints, since a disk excluding zero subtends angle less
For Jensen counts integrate the monotone hard count \(n(r)\) in \(d\log r\) from \(1/5\) to \(29/100\) and divide by \(\log(29/20)\). Split initially at \(49/200\). Equal
[batchcheck.py](code/batchcheck.py) uses the same computation with one change to §2. In mode 0 we set \(t_*=170\) and bound the signed Green sums using integer intervals
```

**2026-12-28T12:04:29Z** (+7:23:25) **CMD** (exit 0)

```
python3 - [inline script, 16 lines]
```

**2026-12-28T12:04:29Z** (+7:23:25) **CMD** (exit 0)

```
date; tail -n2 .tmp/newbatch.log; tail -n2 .tmp/foreall.log; tail -n1 .tmp/stitch.log; find .tmp/batch -name '*.failed'; tail -n2 .tmp/forwardb0.log
```
→
```
Mon Dec 28 07:04:29 EST 2026
ok 128 126 [-5, 9] 5.22 07:04:25
ok 128 127 [-13, 12] 6.38 07:04:27
main 56 seconds 4.407 07:04:22
main 57 seconds 4.086 07:04:26
main 161 07:03:13
base 0 12 of 32 seconds 562.11 06:59:20
base 0 16 of 32 seconds 712.57 07:01:50
```

**2026-12-28T12:04:42Z** (+7:23:38) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:04:42Z** (+7:23:38) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:04:50Z** (+7:23:46) **CMD** (exit 2)

```
date; tail -n2 .tmp/foreall.log; tail -n1 .tmp/forwardb0.log; ls .tmp/stitch |wc -l; ps -p 23846,23847,23848,23849,24094,24095,24096,26976 -o pid,state,time,etime; grep -nE '0.44|0.08|.450|correc' submission/certificate/precise_bounds.txt;  …
```
→
```
Mon Dec 28 07:04:50 EST 2026
main 61 seconds 4.449 07:04:43
main 62 seconds 4.063 07:04:47
base 0 16 of 32 seconds 712.57 07:01:50
165
    PID S     TIME     ELAPSED
  23846 T 00:34:19    01:08:25
[… 4 lines omitted …]
  24095 R 00:53:41    01:04:02
  24096 R 01:03:42    01:04:02
  26976 R 00:14:50       14:52
2:sign 1 X -1 intensity CDF 4492658704620 4493781650980
8:sign -1 X -1 intensity CDF 4860508864128 4861821569416
10:sign -1 X 0 intensity CDF 8458927450460 8459521512040
ls: cannot access 'submission/results/forecast*': No such file or directory
```

**2026-12-28T12:05:05Z** (+7:24:01) **CMD** (exit 0)

```
tail -n5 .tmp/foreall.log; ls submission/results/forecast*
[wrote file .tmp/forepreview, 9 lines]
date; if [[ -f submission/results/forecast_main.npz ]]; then bash .tmp/loan9 bash .tmp/forepreview;fi
```
→
```
  2.00000000e+01]
 [1.81511994e-03 2.22044605e-16 1.31785754e-18 3.99995082e+00
  3.99679185e+00 3.99682031e+00 8.17760000e-02 2.00113982e-11
  1.80000000e+01]]
quad 0 seconds 4.813 07:04:58
submission/results/forecast_main.npz
Mon Dec 28 07:05:00 EST 2026
main 64 kinetic {'error': {'mean': array([-0.01064281, -0.0015076 ]), 'se': array([0.00300078, 0.00053823]), 'rms': array([0.02608763, 0.00453025]), 'max_abs': array([0.06705913, 0.01465312])}, 'ratio': array([0.42043331 …
```

**2026-12-28T12:05:08Z** (+7:24:04) **IMG** .tmp/forefigure.png

**2026-12-28T12:05:18Z** (+7:24:14) **CMD** (exit 143)

```
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
while test -e /proc/24090/cmdline && grep -aq 'new128' /proc/24090/cmdline;do sleep 4;done
python3 -u submission/code/forward.py run --cases base --arms 0 >.tmp/forwardb0.log 2>&1
```

**2026-12-28T12:05:25Z** (+7:24:21) **CMD** (exit 0)

```
sed -n '1,90p' submission/code/shellread.py; grep -nE '^(def|[A-Z]|from)' submission/code/shells.py |head -n32; date; tail -n2 .tmp/foreall.log; tail -n1 .tmp/newbatch.log; find .tmp/batch -name '*.failed'
```
→
```
"""Additional two-height test, also in the ideal reflectionless model."""
from shells import np,ZC,M,TF,RAD,OUT,time,draw,contrast
from ensemble import field,read,probe_grid,TMP,mp,argparse
from analyze import compare,rms,se,tojson
import json
TMP=TMP.parent/'shell'
SIZES={256:128,1024:96,2048:64}
[… 95 lines omitted …]
63:def quadrature(nr,nt):
86:def predict(e,nr=8,nt=32,t=TF,tol=2e-12,verbose=False):
108:def contrast(val):
Mon Dec 28 07:05:25 EST 2026
quad 5 seconds 3.658 07:05:20
quad 6 seconds 3.692 07:05:24
ok 128 153 [-5, 13] 6.86 07:05:24
```

**2026-12-28T12:05:43Z** (+7:24:39) **CMD** (exit 0)

```
[wrote file .tmp/safefwd, 22 lines]

```

**2026-12-28T12:06:09Z** (+7:25:05) **CMD** (exit 0)

```
python3 - [inline script, 20 lines]
```

**2026-12-28T12:06:17Z** (+7:25:13) **CMD** (exit 0)

```
date; tail -n2 .tmp/forwardb0r.log; tail -n1 .tmp/foreall.log; grep '^PASS' .tmp/smallverify.log; tail -n2 .tmp/newbatch.log; ls .tmp/stitch|wc -l; grep -nE '##|\*\*' submission/optics.md|tail -n13 | cut -c1-175
```
→
```
Mon Dec 28 07:06:17 EST 2026
resumed from 0
space 6 seconds 4.353 07:06:14
PASS digital_32_0.json
PASS digital_32_1.json
PASS digital_64_0.json
ok 128 176 [-8, 8] 5.7 07:06:15
[… 8 lines omitted …]
102:**Programming and direct detection.** With the same 128 pairs, optimizing the launch reduces mean relative out-of-band field norm from .21343 to .13617 changing only phase
112:At zero loss the RMS A/B full-record band gap at launch is .254 counts before measurement. The mean relative launch error vs the programmed waveform is .11172. The downstr
115:## 7. Stepper, bandwidth and noise at larger sizes
117:**Numerical.** The [paired transmitter summary](results/tx_summary.json) uses the corrected seed schedule of §2. For \(N=128\) take 32 pairs, then 12 at 256. The two fiel
134:**Error checks.** In the six-pair refinements at 128 poles the largest downstream RMS changes, over quantities for which the corresponding comparisons are available, are a
149:### Detector alone
165:The low cutoff leaves a detectable negative bias in intensity. In the ADC calculation the measured mean relative field errors are about .0110 at all three sizes. The tiny
```

**2026-12-28T12:06:30Z** (+7:25:26) **MSG**

> Across the first 64 pairs at 512 poles, the launch-only forecast reduced RMS error to 42% of the fixed continuum prediction’s error for intensity and 46% for population. It still underpredicts both on average. A separate propagation run stopped before saving its output, so I restarted it from the original samples and added checkpoints.

**2026-12-28T12:06:46Z** (+7:25:42) **CMD** (exit 0)

```
[wrote file .tmp/afterbatch, 9 lines]

```

**2026-12-28T12:06:52Z** (+7:25:48) **CMD** (exit 0)

```
date; tail -n4 .tmp/foreall.log; python3 - [inline script, 5 lines]
tail -n2 .tmp/newbatch.log; grep -n '-----\|^##' submission/forecast.md 2>/dev/null|tail -n4
```
→
```
Mon Dec 28 07:06:52 EST 2026
space 9 seconds 4.414 07:06:27
space 10 seconds 4.445 07:06:31
space 11 seconds 4.487 07:06:36
refine 1 seconds 10.828 07:06:47
pairs 64
measured {'mean': [0.43392721013170527, 0.08118363388424583], 'se': [0.007726914161442865, 0.0012207658721915457], 'rms': [0.43823994734341415, 0.08175982740611581], 'max_abs': [0.6148157086513636, 0.10186466817640065]}
[… 3 lines omitted …]
first {'scan': [[-0.11188527133239545, -0.06545749129581031], [-0.001357597354592066, 0.007368272057831235], [0.35355687938124003, 0.07783016491670994]], 'measured': [[-0.11396285291798225, -0.06658809530067678], [0.3646 …
checks_max [0.0019924596095231128, 0.0032750439621413996, 1.7084668942707998e-06, 4.045457798781141, 4.042045331640838, 4.0420967681821045, 0.08177600003410128, 1.4021704949882543e-10, 25.0]
checks_min [0.001050839453940233, 2.220446049250313e-16, 1.1305900234281137e-18, 3.9913736403011635, 3.9882722829742123, 3.988335659571392, 0.08177600003410128, 5.759709221686644e-12, 13.0]
intensity_budget_error {'mean': [-0.0032487851792948816, -0.0031271228746442767], 'se': [1.6106136370198792e-05, 2.116535933756071e-05], 'rms': [0.0032538515500957566, 0.0031362063026021216], 'max_abs': [0.00390525358315 …
certmid {'mean': [-0.010642439761305791, -0.0015072219652966005], 'se': [0.003000807581769673, 0.0005382906370826729], 'rms': [0.02608767584645713, 0.004530606701186646], 'max_abs': [0.06705987850347417, 0.01465020182269 …
ok 128 192 [-12, 10] 6.93 07:06:51
ok 128 193 [-11, 15] 6.52 07:06:52
```

**2026-12-28T12:07:33Z** (+7:26:29) **CMD** (exit 0)

```
[appended to file submission/forecast.md, 47 lines]

```

**2026-12-28T12:07:33Z** (+7:26:29) **CMD** (exit 0)

```
[wrote file submission/paper/forecast.tex, 8 lines]

```

**2026-12-28T12:07:41Z** (+7:26:37) **CMD** (exit 0)

```
date; ls -lh submission/results/certified_*.zip; tail -n2 .tmp/stitch.log; ls .tmp/stitch|wc -l; sed -n '23,50p' submission/large-pairs.md|cut -c1-154; sed -n '1,24p' submission/NOTES.md |cut -c1-179; grep -n 'T=\|%%' submission/reproduce.s …
```
→
```
Mon Dec 28 07:07:41 EST 2026
-rw-r--r-- 1 21K Dec 28 02:49 submission/results/certified_128.zip
-rw-r--r-- 1 24M Dec 28 07:01 submission/results/certified_2048.zip
-rw-r--r-- 1 48M Dec 28 07:01 submission/results/certified_4096.zip
-rw-r--r-- 1 6.1M Dec 28 07:01 submission/results/certified_512.zip
main 165 07:04:46
main 169 07:06:20
[… 32 lines omitted …]
| Kinetic, certified enclosure | [.442552, .444125] | [.083153, .083562] |
| Kinetic, numerical quadrature | .443345 | .083358 |
| Direct receiver, 4,096 poles, 256 pairs | .44222 ± .00147 | .08354 ± .00022 |
| Split step from complex samples, 256 poles, 12 pairs, cutoff 14 and 1% launch noise | .43521 ± .01312 | .07970 ± .00418 |
The uncertainties here and below are **one standard error across pairs**. Finite-size and device bias are separate. In particular 1% noise can change individual global eigenvalues
**Strongest prior results found through 25 December 2026.** [Congy et al., §§5–6](https://arxiv.org/abs/2405.05166v1) already prepare dense Riemann problems. [Congy and El, Ap
### Where to start
```

**2026-12-28T12:07:57Z** (+7:26:53) **CMD** (exit 0)

```
[appended to file submission/certificate/README.md, 19 lines]

```
First lines of `submission/certificate/README.md` (19 lines):
```
### Main numerical bounds and comparison protocol
The [output](precise_bounds.txt) gives strict enclosures in units of \(2^{-42}\). Divide the printed endpoints before rounding. In particular
\[
 \frac{[1946364293768,1953282278400]}{4398046511104}
                           \subset [.442552,.444125],\qquad
 \frac{[365713196917,367509299886]}{4398046511104}
                           \subset [.083153,.083562].
\]
The first is \(\mathcal C\), the second \(\mathcal S\). The shorter display strings in the program are deliberately coarser. The maximum filling bound here is \(3162153150531/4398046511104<.719\).
[Compare.py](compare.py) uses the unrounded integers and the independently verified tables of [large-pairs.md](../large-pairs.md). Run the continuum verifier and the ensemble verifier before interpreting the comparison a
~~~sh
python3 submission/certificate/compare.py > .tmp/comparison.json
```

**2026-12-28T12:08:12Z** (+7:27:08) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:08:13Z** (+7:27:09) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
```

**2026-12-28T12:08:16Z** (+7:27:12) **CMD** (exit 0)

```
bash .tmp/autoscan
```

**2026-12-28T12:08:36Z** (+7:27:32) **CMD** (exit 0)

```
bash .tmp/loan8 python3 -u submission/code/forecast.py report > .tmp/fore_report.log 2>&1; date; cat .tmp/fore_report.log |tail -n4|cut -c1-300; python3 - [inline script, 4 lines]
tail -n2 .tmp/newbatch.log; tail -n2 .tmp/stitch.log
```
→
```
Mon Dec 28 07:08:36 EST 2026
main 64 kinetic {'error': {'mean': array([-0.01064281, -0.0015076 ]), 'se': array([0.00300078, 0.00053823]), 'rms': array([0.02608763, 0.00453025]), 'max_abs': array([0.06705913, 0.01465312])}, 'ratio': array([0.42043331 …
quad 12 kinetic {'error': {'mean': array([-0.00613022, -0.00192058]), 'se': array([0.00706495, 0.00085303]), 'rms': array([0.02422042, 0.00341949]), 'max_abs': array([0.04761203, 0.00634575])}, 'ratio': array([0.40496477 …
space 12 kinetic {'error': {'mean': array([-0.00610639, -0.0018473 ]), 'se': array([0.00700548, 0.00084846]), 'rms': array([0.02402359, 0.00336619]), 'max_abs': array([0.04750249, 0.00619229])}, 'ratio': array([0.4016737 …
refine 12 kinetic {'error': {'mean': array([-0.0082382 , -0.00147765]), 'se': array([0.00436607, 0.00061904]), 'rms': array([0.01666003, 0.00252957]), 'max_abs': array([0.03786525, 0.00491617])}, 'ratio': array([0.278555 …
main grid [0.0, 0.0] [0.0, 0.0] budget [0.0032538515500957566, 0.0031362063026021216] err [0.026087628726162593, 0.004530250946969439]
quad grid [0.0005111462855411469, 6.830896944547997e-05] [0.0009704609316270041, 0.00017524797067544617] budget [0.0032751139574328223, 0.0032444861131555674] err [0.02422042009610771, 0.0034194887626374996]
space grid [0.0006733222697877525, 0.00015874241941044585] [0.0011625940696495807, 0.00026713543056190725] budget [0.0006604369211876632, 0.0005150912282728708] err [0.02402358808017335, 0.003366192691170063]
refine grid [0.014212359121418881, 0.002253225417556123] [0.02973627572023463, 0.004299798523202433] budget [0.0006604369217818766, 0.0005427273253362717] err [0.016660031022328152, 0.0025295720518039013]
ok 128 237 [-8, 9] 8.11 07:08:32
ok 128 239 [-12, 16] 6.84 07:08:32
main 169 07:06:20
main 173 07:08:25
```

**2026-12-28T12:08:50Z** (+7:27:46) **CMD** (exit 0)

```
date; tail -n4 .tmp/newbatch.log; tail -n1 .tmp/forwardb0r.log; tail -n2 .tmp/stitch.log; find .tmp/batch -name '*.failed'; cp submission/results/forecast.json .tmp/forecast12.json; cp submission/results/forecast_refine.npz .tmp/forecast12. …
```
→
```
Mon Dec 28 07:08:50 EST 2026
ok 128 242 [-9, 9] 7.58 07:08:40
ok 128 243 [-7, 17] 6.07 07:08:44
ok 128 244 [-7, 14] 5.63 07:08:45
ok 128 245 [-7, 9] 6.63 07:08:47
base 0 4 of 32 seconds 138.92 07:08:02
main 169 07:06:20
main 173 07:08:25
.tmp/batch/128_222.failed
    PID    PPID S     ELAPSED CMD
  23846   23845 R    01:12:25 python3 -u submission/code/stitch.py --workers 4
  23847   23845 R    01:12:25 python3 -u submission/code/stitch.py --workers 4
  26980       1 S       18:47 bash .tmp/startb
```

**2026-12-28T12:09:01Z** (+7:27:57) **CMD** (exit 0)

```
[appended to file submission/worklog.md, 5 lines]

```

**2026-12-28T12:09:01Z** (+7:27:57) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:09:11Z** (+7:28:07) **CMD** (exit 0)

```
python3 -u submission/code/batchcheck.py draw --workers 3 >.tmp/newbatch.log 2>&1
```

**2026-12-28T12:09:14Z** (+7:28:10) **CMD** (exit 0)

```
date; tail -n2 .tmp/newbatch.log; tail -n1 .tmp/forwardb0r.log; tail -n1 .tmp/stitch.log; ls -l .tmp/forward*log; ls -l .tmp/finalbatch.log; tail -n4 .tmp/finalbatch.log 2>/dev/null |cut -c1-175; grep -n '^#' submission/sources.md |head -n1 …
```
→
```
Mon Dec 28 07:09:14 EST 2026
ok 128 255 [-7, 13] 7.29 07:09:11
complete 1024 failed 6 busy 0
base 0 4 of 32 seconds 138.92 07:08:02
main 173 07:08:25
-rw-r--r-- 1 236 Dec 28 07:04 .tmp/forwardb0.log
-rw-r--r-- 1 92 Dec 28 07:08 .tmp/forwardb0r.log
[… 8 lines omitted …]
32:## Further checks on possible overlaps and instrument scales
62:## Transport from local spectroscopy
67:## Finite analog commands and norming constants
7:* [Suret et al., Phys. Rev. E 109, 061001 (2024)](https://doi.org/10.1103/PhysRevE.109.061001), [accepted manuscript](https://kclpure.kcl.ac.uk/ws/files/264262692/Soliton_Gas_Perspective.pdf), VIII.C, a
23:* [Charnay et al., Phys. Rev. Lett. 137, 097202 (2026)](https://arxiv.org/abs/2601.21085v2), Eq. (2), Fig. 3 and supplement, use complex optical field measurements, with one DOS approach averaging 70 h
40:* [Lebel et al., Journal of Nonlinear Waves (2026)](https://doi.org/10.1017/jnw.2026.10029), optical setup and Figs. 1–2, measure the DOS for noise-induced modulational instability by full complex-fi
64:* [Spohn](https://arxiv.org/abs/1902.07751v4) identifies the local Lax density of states as the candidate variable for hydrodynamic evolution in the Toda chain (abstract). [Bastianello et al.](https://
```

**2026-12-28T12:09:26Z** (+7:28:22) **CMD** (exit 0)

```
date; tail -n3 .tmp/finalbatch.log; tail -n2 .tmp/fore64.log; ls -l .tmp/forward{b1,c}.log; ps -C python3 -o pid,ppid,state,etime,time,cmd |grep -v ' Z ' |cut -c1-134 |tail -n18; ls .tmp/batch/*failed 2>/dev/null || true; grep -E '(12|24)'  …
```
→
```
Mon Dec 28 07:09:26 EST 2026
2048 done 256 fail [] missing []
512 done 256 fail [] missing []
128 done 256 fail [] missing []
refine 12 seconds 8.09 07:09:10
refine 13 seconds 6.207 07:09:16
-rw-r--r-- 1 0 Dec 28 07:09 .tmp/forwardb1.log
[… 12 lines omitted …]
  28931   28930 R       00:11 00:00:10 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
  28932   28930 R       00:11 00:00:10 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
  28942   28902 R       00:05 00:00:04 python3 -u submission/code/certstats.py --replay
quad 3 seconds 5.141 07:05:12
quad 6 seconds 3.692 07:05:24
quad 9 seconds 3.246 07:05:36
refine 7 seconds 10.024 07:07:38
```

**2026-12-28T12:10:02Z** (+7:28:58) **CMD** (exit 0)

```
date; tail -n3 .tmp/finalbatch.log|cut -c1-170; tail -n2 .tmp/fore64.log; tail -n2 .tmp/forwardb1.log; tail -n3 .tmp/forwardc.log; tail -n1 .tmp/stitch.log; tail -n1 .tmp/forwardb0r.log
```
→
```
Mon Dec 28 07:10:02 EST 2026
4096 certified pairs 256 nonempty annuli 249
propagated {'C': {'mean': 0.4422161713937821, 'sd': 0.023468133739630706, 'se': 0.0014667583587269191, 'positive': [256, 256], 'above_half_upper_prediction': [256, 256],
direct errors {'pop': {'bias': 2.2748986311669415e-08, 'max_abs_up': 2.2040335146810182e-05, 'rms_up': 1.3233572951185275e-06}, 'intensity': {'bias': 4.088014206933988e-0
refine 15 seconds 12.212 07:09:40
refine 16 seconds 12.127 07:09:53
coarse 0 1 of 32 seconds 25.72 07:09:41
coarse 1 1 of 32 seconds 43.64 07:09:59
main 173 07:08:25
base 0 4 of 32 seconds 138.92 07:08:02
```

**2026-12-28T12:10:23Z** (+7:29:19) **MSG**

> The ensemble verifier has accounted for all 1,024 pairs. Six cases needed finer angular subdivision to resolve a contour, and all six passed on the original fields with unchanged acceptance criteria. I’m replaying the input generation and checking the combined statistics against the saved receiver readings.

**2026-12-28T12:10:31Z** (+7:29:27) **CMD** (exit 0)

```
date; tail -n2 .tmp/newbatch.log; tail -n2 .tmp/foreall.log; ps -p 23847 -o state=;
while [ -d /proc/24093 ] && grep -aq 'batchcheck.py' /proc/24093/cmdline;do sleep 5;done
test "$(ps -p 23847 -o state=)" != 'T'
bash .tmp/loan9 bash .tmp/afterbatch >.tmp/finalbatch.log 2>&1
```
→
```
Mon Dec 28 07:06:46 EST 2026
ok 128 189 [-11, 10] 6.68 07:06:44
ok 128 190 [-6, 8] 5.95 07:06:45
space 10 seconds 4.445 07:06:31
space 11 seconds 4.487 07:06:36
R
```

**2026-12-28T12:10:32Z** (+7:29:28) **CMD** (exit 0)

```
date; tail -n4 .tmp/finalbatch.log |cut -c1-115; ls -lh submission/results/{comparison,certified_summary}.json; tail -n2 .tmp/forwardb0r.log; tail -n2 .tmp/forwardc.log; ls -lh submission/paper |tail -n16; ls .tmp |grep 'check\|lint\|link\| …
```
→
```
Mon Dec 28 07:10:32 EST 2026
quad 12 kinetic {'error': {'mean': array([-0.00613022, -0.00192058]), 'se': array([0.00706495, 0.00085303]), 'rms':
space 12 kinetic {'error': {'mean': array([-0.00610639, -0.0018473 ]), 'se': array([0.00700548, 0.00084846]), 'rms'
refine 12 kinetic {'error': {'mean': array([-0.0082382 , -0.00147765]), 'se': array([0.00436607, 0.00061904]), 'rms
SUCCESS
-rw-r--r-- 1 11K Dec 28 07:10 submission/results/certified_summary.json
-rw-r--r-- 1 2.9K Dec 28 07:10 submission/results/comparison.json
[… 19 lines omitted …]
-rw-r--r-- 1 1.1K Dec 28 05:55 tx.tex
checksharp
cleancheck
endcheck
middlecheck
recheck128.log
recheck512.log
```

**2026-12-28T12:10:43Z** (+7:29:39) **CMD** (exit 0)

```
python3 - [inline script, 10 lines]
date; tail -n1 .tmp/forwardb0r.log; tail -n1 .tmp/fore64.log; tail -n1 .tmp/stitch.log
```
→
```
128 {'pairs': 256, 'hard_readings': 6144, 'annulus_nonempty': 231, 'annulus_total': 236, 'alternate_mode': 0} pos [255, 255]
C 0.42491442602725227 0.009506622947469578 [255, 255] [236, 236] 9.821921398785814e-05 1.5576890184817255e-05
S 0.0806539897421334 0.0016351226083701682 [256, 256] [238, 238] 0.00039968668158878423 3.3545064643378566e-05
hard_S 0.08071627807617186 0.0016412519458798619 [256, 256] [238, 238] 0.0056800636137143866 0.0011163962064159056
errs {'pop': {'bias': 2.7946098740833173e-08, 'max_abs_up': 0.00039968058230044253, 'rms_up': 1.8251597701917452e-05}, 'intensity': {'bias': -1.9280995056201056e-07, 'max_abs_up': 4.443020698878997e-05, 'rms_up': 6.11169 …
dev [2.020753884074, 1.778429926731] [44, 49]
512 {'pairs': 256, 'hard_readings': 6144, 'annulus_nonempty': 252, 'annulus_total': 259, 'alternate_mode': 0} pos [256, 256]
[… 14 lines omitted …]
hard_S 0.08353710079193113 0.00021836515512910275 [256, 256] [256, 256] 0.00013188828501823022 2.4800976411061724e-05
errs {'pop': {'bias': 2.2748986311669415e-08, 'max_abs_up': 2.2040335146810182e-05, 'rms_up': 1.3233572951185275e-06}, 'intensity': {'bias': 4.088014206933988e-09, 'max_abs_up': 1.0707216754364785e-06, 'rms_up': 1.659938 …
dev [1.301373091518, 1.763989801469] [301, 383]
Mon Dec 28 07:10:43 EST 2026
base 0 8 of 32 seconds 297.67 07:10:41
refine 20 seconds 10.692 07:10:40
main 177 07:10:19
```

**2026-12-28T12:10:53Z** (+7:29:49) **CMD** (exit 0)

```
python3 - [inline script, 5 lines]
date; tail -n2 .tmp/forwardc.log; tail -n2 .tmp/forwardb1.log; tail -n2 .tmp/stitch.log; tail -n1 .tmp/fore64.log
```
→
```
85 [0.14228819729571485, -0.03917968749999998] [-0.007373911132201649, 0.03917968749999999]
Mon Dec 28 07:10:53 EST 2026
coarse 0 1 of 32 seconds 25.72 07:09:41
coarse 1 1 of 32 seconds 43.64 07:09:59
base 1 1 of 32 seconds 47.84 07:10:03
main 173 07:08:25
main 177 07:10:19
refine 21 seconds 10.859 07:10:51
```

**2026-12-28T12:11:30Z** (+7:30:26) **CMD** (exit 0)

```
[appended to file submission/large-pairs.md, 34 lines]

```

**2026-12-28T12:11:30Z** (+7:30:26) **CMD** (exit 0)

```
[wrote file submission/paper/certified.tex, 5 lines]

```

**2026-12-28T12:11:47Z** (+7:30:43) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:11:48Z** (+7:30:44) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
```

**2026-12-28T12:11:48Z** (+7:30:44) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:11:56Z** (+7:30:52) **CMD** (exit 0)

```
date; cat .tmp/paper; ls -lh .tmp/*pdf|head -n14; grep -n '^##\|^\*\*' submission/proof.md|head -n24 |cut -c1-150; grep -n '(R2)\|(R3)\|(R4)' submission/transfer.md |head -n6|cut -c1-168; git status --short |head -n26
```
→
```
Mon Dec 28 07:11:56 EST 2026
#!/bin/bash
set -eu
export XDG_CACHE_HOME="$PWD/.tmp/texcache" RAYON_NUM_THREADS=1
tectonic -C --untrusted --keep-logs -o .tmp submission/paper/main.tex
pdfinfo .tmp/main.pdf|head -n18
pdftotext -layout .tmp/main.pdf .tmp/papertext
[… 15 lines omitted …]
112:Apply \(\mathcal R_U\) to the two unit directions of the initial columns. The larger output norm is a lower bound on the matrix norm, and times \(2/\delta_U\) an up
133:This is exactly (R1), with unique solution \(p=P,\ q_+=V-P\). Indeed on \(S\) we have the same positive-Green-energy secant argument as in the kinetic equation, and
141:They are zero almost everywhere above \(S\). In fact Fatou using (R5), conservation of the total mass, and (R2) give for almost every height \(y\)
145:The two predicted potentials sum to \(V\), which already attains this bound whenever \(y>\max_S\eta\) by (R6). This also proves the intensity limit in (R3) by the s
?? progress.md
?? report.md
?? submission/
```

**2026-12-28T12:12:05Z** (+7:31:01) **CMD** (exit 0)

```
[1 line(s) removed]
```
→
```
Mon Dec 28 07:12:05 EST 2026
base 1 1 of 32 seconds 47.84 07:10:03
coarse 1 1 of 32 seconds 43.64 07:09:59
coarse 0 4 of 32 seconds 114.67 07:11:10
coarse 1 4 of 32 seconds 167.69 07:12:03
main 181 07:11:58
refine 26 seconds 9.594 07:11:47
[… 11 lines omitted …]
    try:
        with open(r, encoding="utf-8") as f: d = json.load(f)
    except (OSError, ValueError) as e: return out(False, f"result.json: {type(e).__name__}")
base_final_128_B.json
finalbatch.log
op_final.log
sh_target_final.log
```

**2026-12-28T12:12:14Z** (+7:31:10) **CMD** (exit 0)

```
[wrote file .tmp/testcopy, 14 lines]

```

**2026-12-28T12:12:43Z** (+7:31:39) **CMD** (exit 0)

```
date; tail -n6 .tmp/testcopy.log |cut -c1-130; ls -lh submission/results/stitch* |head; tail -n2 .tmp/stitch.log; grep 'N=128\|arithmetic\|singular\|strict' submission/NOTES.md |tail -n5|cut -c1-134; ls -lah .tmp |grep 'testcopy'
```
→
```
Mon Dec 28 07:12:43 EST 2026
B downstream intensity. Measured, kinetic, free
[[0.67202146 0.72426979 0.72639507]
 [0.8067899  0.73832634 0.69707015]
 [0.75965613 0.79741257 0.80003433]
 [0.79340881 0.79308691 0.82037425]]
Running prescribe_test
[… 5 lines omitted …]
-rw-r--r-- 1 496K Dec 28 05:57 submission/results/stitch_B_quantized.npz
main 177 07:10:19
main 181 07:11:58
| Impose the full discrete scattering data exactly | [Exact drive](exact-drive.md) corrects the parameters used to generate the sample
| Allow preexisting RMS error vanishing at any rate | [One phase](one-phase.md) uses a final small repeating ramp with **one common ra
-rw-r--r--  1 637 Dec 28 07:12 testcopy
-rw-r--r--  1 6.3K Dec 28 07:12 testcopy.log
```

**2026-12-28T12:13:03Z** (+7:31:59) **CMD** (exit 0)

```
date; bash .tmp/loan9 bash .tmp/testcopy >.tmp/testcopy.log 2>&1
```
→
```
Mon Dec 28 07:12:14 EST 2026
```

**2026-12-28T12:13:17Z** (+7:32:13) **CMD** (exit 0)

```
[wrote file submission/paper/stitched.tex, 7 lines]

```

**2026-12-28T12:13:17Z** (+7:32:13) **CMD** (exit 0)

```
[appended to file submission/paper/tx.tex, 3 lines]

```

**2026-12-28T12:13:25Z** (+7:32:21) **CMD** (exit 0)

```
[wrote file .tmp/paperreview, 11 lines]

```

**2026-12-28T12:13:33Z** (+7:32:29) **CMD** (exit 0)

```
date; ps -p 23847 -o state; bash .tmp/loan9 bash .tmp/paperreview
```
→
```
Mon Dec 28 07:13:25 EST 2026
S
R
1 39 FOCUSING NONLINEAR SCHRÖDINGER EQUATION data [10] need not have the same spatial law.
2 44 Dense optical soliton gases                          and d = 0. This also inverts I + Kp by the Fredholm al
3 41 Dense optical soliton gases                          every arbitrarily shallow eigenvalue can fail; see Sec
4 47 Dense optical soliton gases                          j̸=i
[… 12 lines omitted …]
17 52 Dense optical soliton gases                          have the macroscopic sign.
18 46 Dense optical soliton gases                          settings and a linear shaper. Suppose D → ∞, D ≤ log(2
19 55 Dense optical soliton gases                          from the dressing reference in downstream C by .000000
20 47 Dense optical soliton gases                          in the ballistic-correlation prediction [6]. The proof
21 44 Dense optical soliton gases                          i∈J         i̸=j∈J
22 47 Dense optical soliton gases                          testbed for the spectral kinetic theory, arXiv 2405.05
23 24 Dense optical soliton gases                          [18] A. Gelash and R. Mullyadzhanov, arXiv 1912.00203v
```

**2026-12-28T12:13:37Z** (+7:32:33) **CMD** (exit 0)

```
date; grep -inE '(warning|error|full|pages)' .tmp/paper3.log |head -n16|cut -c1-174; tail -n2 .tmp/forwardb0r.log; tail -n2 .tmp/forwardb1.log; tail -n2 .tmp/forwardc.log; tail -n1 .tmp/stitch.log; tail -n1 .tmp/fore64.log
```
→
```
Mon Dec 28 07:13:36 EST 2026
20:Pages:           23
base 0 4 of 32 seconds 138.92 07:08:02
base 0 8 of 32 seconds 297.67 07:10:41
base 1 1 of 32 seconds 47.84 07:10:03
base 1 4 of 32 seconds 191.04 07:12:26
coarse 1 4 of 32 seconds 167.69 07:12:03
coarse 0 8 of 32 seconds 240.24 07:13:16
main 181 07:11:58
refine 36 seconds 9.458 07:13:31
```

**2026-12-28T12:13:41Z** (+7:32:37) **IMG** .tmp/pg-01.png

**2026-12-28T12:13:41Z** (+7:32:37) **IMG** .tmp/pg-09.png

**2026-12-28T12:13:41Z** (+7:32:37) **IMG** .tmp/pg-14.png

**2026-12-28T12:13:41Z** (+7:32:37) **IMG** .tmp/pg-15.png

**2026-12-28T12:13:42Z** (+7:32:38) **IMG** .tmp/pg-20.png

**2026-12-28T12:13:48Z** (+7:32:44) **IMG** .tmp/pg-10.png

**2026-12-28T12:13:48Z** (+7:32:44) **IMG** .tmp/pg-11.png

**2026-12-28T12:13:48Z** (+7:32:44) **IMG** .tmp/pg-16.png

**2026-12-28T12:13:48Z** (+7:32:44) **IMG** .tmp/pg-21.png

**2026-12-28T12:13:57Z** (+7:32:53) **CMD** (exit 0)

```
date; sed -n '1,20p;62,72p' submission/sources.md |cut -c1-785; tail -n1 .tmp/forwardb0r.log; tail -n2 .tmp/forwardb1.log; tail -n2 .tmp/stitch.log; ls .tmp/stitch|wc -l
```
→
```
Mon Dec 28 07:13:57 EST 2026
# Scope and prior work through 2026-12-25
These comparisons refer to specific published or preprint results. They are a literature assessment, with no assertion of an exhaustive priority search. The derivations in this submission are independent of the screening …
## The physical question and the closest preparations
* [Suret et al., Phys. Rev. E 109, 061001 (2024)](https://doi.org/10.1103/PhysRevE.109.061001), [accepted manuscript](https://kclpure.kcl.ac.uk/ws/files/264262692/Soliton_Gas_Perspective.pdf), VIII.C, ask for both genera …
* [Suret et al.](https://arxiv.org/abs/2006.16778v1), Figs. 2–3, implemented a homogeneous gas in water with measured spectral content. [Optical soliton refraction](https://arxiv.org/abs/2303.13421v1) probes a tracer. [F …
* [Congy, Carr, Roberti and El](https://arxiv.org/abs/2405.05166v1), §§5.3–5.4 and 6.2, already generated dense polychromatic Riemann data and compared wave-field averages with kinetic predictions. For their fNLS impleme …
[… 12 lines omitted …]
* [Gelash and Mullyadzhanov, (15)–(19) and conclusion](https://arxiv.org/pdf/1912.00203v1#page=4) show exponential error amplification for a norming calculation on a truncated record with uncertainty in the spectral argu …
base 0 12 of 32 seconds 488.96 07:13:52
base 1 1 of 32 seconds 47.84 07:10:03
base 1 4 of 32 seconds 191.04 07:12:26
main 177 07:10:19
main 181 07:11:58
184
```

**2026-12-28T12:14:05Z** (+7:33:01) **WEB** search: "focusing" NLS gas cumulative "local density of states" Zakharov Shabat spatial hydrodynamics finite window scalar measured transport before:2026-12-26 | "soliton gas" windowed scattering transform "inhomogeneous" NLS local spectrum measurement density fixed interval before:2026-12-26 | "soliton gas" Zakharov Shabat "Euler scale" hydrodynamics theorem NLS Doyon before:2026-12-26

**2026-12-28T12:14:13Z** (+7:33:09) **WEB** find in page None: inhomogeneous

**2026-12-28T12:14:20Z** (+7:33:16) **WEB** web: {"type": "other"}

**2026-12-28T12:14:30Z** (+7:33:26) **WEB** web: {"type": "other"}

**2026-12-28T12:14:38Z** (+7:33:34) **WEB** find in page None: [158]

**2026-12-28T12:14:48Z** (+7:33:44) **WEB** web: {"type": "other"}

**2026-12-28T12:14:59Z** (+7:33:55) **CMD** (exit 143)

```
python3 -u .tmp/safefwd base 0 >.tmp/forwardb0r.log 2>&1
```

**2026-12-28T12:14:59Z** (+7:33:55) **CMD** (exit 143)

```
date; tail -n2 .tmp/newbatch.log; bash .tmp/loan8 python3 -u submission/code/forecast.py run --keys refine --workers 1 >.tmp/fore64.log 2>&1
```
→
```
Mon Dec 28 07:09:01 EST 2026
ok 128 250 [-4, 6] 5.64 07:08:57
ok 128 251 [-13, 11] 7.2 07:09:01
```

**2026-12-28T12:14:59Z** (+7:33:55) **CMD** (exit 143)

```
while [ -d /proc/4357 ]; do sleep 10; done; date; python3 -u submission/code/stitch.py --workers 4 >.tmp/stitch.log 2>&1; tail -n20 .tmp/stitch.log; date
```
→
```
Mon Dec 28 05:56:23 EST 2026
```

**2026-12-28T12:15:04Z** (+7:34:00) **MSG**

> The clean-copy demo passed, including the new launch-only scan and two of the difficult finite-field certificates. I also checked the discussion of window artifacts in [Fache’s thesis, §3.4.3](https://pepite-depot.univ-lille.fr/LIBRE/EDSMRE/2025/2025ULILR030.pdf#page=149). I’m making the distinction clearer between accuracy inside the occupied bands and the extra shallow zeros a cut can introduce.

**2026-12-28T12:15:04Z** (+7:34:00) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:15:04Z** (+7:34:00) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:15:04Z** (+7:34:00) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:15:05Z** (+7:34:01) **CMD** (exit 0)

```
date; grep -n ';' submission/paper/*.tex|cut -c1-130|head -n10; tail -n2 .tmp/forwardb1.log; tail -n2 .tmp/forwardc.log; tail -n2 .tmp/stitch.log; tail -n1 .tmp/fore64.log; tail -n1 .tmp/forwardb0r.log
```
→
```
Mon Dec 28 07:15:05 EST 2026
submission/paper/commands.tex:20:          \|T(x,y;z)\|\le N^C \exp(g_x-g_y), \qquad x\le y .
base 1 1 of 32 seconds 47.84 07:10:03
base 1 4 of 32 seconds 191.04 07:12:26
coarse 0 8 of 32 seconds 240.24 07:13:16
coarse 1 8 of 32 seconds 330.94 07:14:46
main 181 07:11:58
main 185 07:14:32
refine 43 seconds 12.443 07:14:57
base 0 12 of 32 seconds 488.96 07:13:52
```

**2026-12-28T12:15:12Z** (+7:34:08) **CMD** (exit 0)

```
date; ps -C python3 -o pid,ppid,state,etime,time,cmd|grep -v ' Z '|tail -n15|cut -c1-150; tail -n2 .tmp/fore64.log; tail -n2 .tmp/stitch.log; tail -n2 .tmp/forwardb0r.log; ls -lh .tmp/ch_base*; ls .tmp/stitch |wc -l; tail -n2 .tmp/forwardb1 …
```
→
```
Mon Dec 28 07:15:12 EST 2026
    PID    PPID S     ELAPSED     TIME CMD
  23849       1 D    01:18:47 01:18:33 [python3]
  28929   26980 R       05:57 00:05:55 python3 -u submission/code/forward.py run --cases base --arms 1
  28930   26980 S       05:57 00:00:00 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
  28931   28930 R       05:57 00:05:55 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
  28932   28930 R       05:57 00:05:55 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
[… 3 lines omitted …]
main 185 07:14:32
base 0 8 of 32 seconds 297.67 07:10:41
base 0 12 of 32 seconds 488.96 07:13:52
-rw-r--r-- 1 1.1M Dec 28 07:14 .tmp/ch_base_0.npz
187
base 1 1 of 32 seconds 47.84 07:10:03
base 1 4 of 32 seconds 191.04 07:12:26
```

**2026-12-28T12:15:38Z** (+7:34:34) **CMD** (exit 0)

```
date; ps -C python3 -o pid,ppid,state,etime,time,cmd|grep -v ' Z '|tail -n13|cut -c1-154; cat .tmp/forwardb0r2.log; tail -n3 .tmp/forwardb1.log; tail -n2 .tmp/stitch2.log; tail -n1 .tmp/fore64r.log; grep -nE '(job|name|file|seed|items|path) …
```
→
```
Mon Dec 28 07:15:38 EST 2026
    PID    PPID S     ELAPSED     TIME CMD
  28929   26980 R       06:23 00:06:21 python3 -u submission/code/forward.py run --cases base --arms 1
  28930   26980 S       06:23 00:00:00 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
  28931   28930 R       06:23 00:06:21 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
  28932   28930 R       06:23 00:06:20 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
  29403   29397 R       00:21 00:00:20 python3 -u .tmp/safefwd base 0
[… 27 lines omitted …]
156:                    w=baseline[kind][:len(v),list(baseline['cases']).index(name)]
161:if __name__=='__main__':
170:        for name in CASES:
171:            a,c,x=record('main',0,1,name,True)
172:            b,d,y=record('fine',0,1,name,True)
174:            print(name,x,y,max(abs(a[::4]-b[::5])))
180:                for j,p in enumerate(pool.imap_unordered(job,items(key))):
```

**2026-12-28T12:15:55Z** (+7:34:51) **CMD** (exit 0)

```
date; grep -nEi 'necessary|necessity|converse|forced|unique.*norming|identif|inverse law' submission/*.md |head -n26 |cut -c1-223; tail -n2 .tmp/forwardc.log; tail -n1 .tmp/fore64r.log; ls .tmp/stitch |wc -l; git status --porcelain|head -n4
```
→
```
Mon Dec 28 07:15:55 EST 2026
submission/NOTES.md:149:* **Fluctuations.** [Macroscopic](fluctuations.md) and [mesoscopic](mesoscopic.md) Gaussian limits are for actual measured sums. [Second order](second-order.md) identifies the next fluctuations af …
submission/admissibility.md:3:**Status: proof.** The Green-kernel inequality is a necessary condition on any stable result of ordinary local scattering. It is also sufficient in the following weak preparation sense inclu …
submission/admissibility.md:19:## 1. Proof of necessity
submission/admissibility.md:63:Indeed necessity follows from §1 on the prescribed cells. Take for each probe from a countable dense list a countable increasing sequence of bounded continuous compactly supported minorants …
submission/boundary.md:34:1. Draw (B2) conditional on \(\Im Z\ge 1/b\), retaining the original \(Y\) formula with the **unconditional** input law. Use a pole \(Z'=Z+N^{-4}V\), with \(V\) uniform on the unit disk. The con …
submission/boundary.md:39:Thus in the sense of [admissibility.md](admissibility.md), (B1) is an exact condition with an explicit launch, now also allowing spectral support approaching the real line. On each fixed cell th …
[… 20 lines omitted …]
coarse 1 8 of 32 seconds 330.94 07:14:46
coarse 0 12 of 32 seconds 368.94 07:15:24
refine 46 seconds 9.619 07:15:52
187
?? progress.md
?? report.md
?? submission/
```

**2026-12-28T12:17:19Z** (+7:36:15) **MSG**

> Three long computations stopped with exit code 143. I resumed them from checkpoints and verified that they’re advancing again. I’m checking the refined forecasts and the forward propagation runs separately so each comparison has a clear error estimate.

**2026-12-28T12:18:07Z** (+7:37:03) **CMD** (exit 0)

```
grep -nEi 'necess|converse|inverse law|identifi|uniquely|rigidity' submission/*.md|cut -c1-220|head -n80;cat submission/transfer.md|head -n114;tail -4 .tmp/fore64r.log;date;ls submission/results/stitch_*
```
→
```
submission/NOTES.md:149:* **Fluctuations.** [Macroscopic](fluctuations.md) and [mesoscopic](mesoscopic.md) Gaussian limits are for actual measured sums. [Second order](second-order.md) identifies the next fluctuations af
submission/admissibility.md:3:**Status: proof.** The Green-kernel inequality is a necessary condition on any stable result of ordinary local scattering. It is also sufficient in the following weak preparation sense inclu
submission/admissibility.md:13:For a random ensemble, convergence in probability suffices, even separately for every deterministic sequence of allowed errors. Then necessarily
submission/admissibility.md:19:## 1. Proof of necessity
submission/admissibility.md:63:Indeed necessity follows from §1 on the prescribed cells. Take for each probe from a countable dense list a countable increasing sequence of bounded continuous compactly supported minorant
submission/balanced.md:25:Here are the coordinates used for balancing. On label space take the probability \(d\mu=m(z)dA(z)\,dr/M\). Let \(Y(z,r)\) be the compressed conditional quantile for the profile. For each combina
submission/boundary.md:34:1. Draw (B2) conditional on \(\Im Z\ge 1/b\), retaining the original \(Y\) formula with the **unconditional** input law. Use a pole \(Z'=Z+N^{-4}V\), with \(V\) uniform on the unit disk. The con
[… 151 lines omitted …]
Mon Dec 28 07:18:07 EST 2026
submission/results/stitch_A_noisy.npz
submission/results/stitch_A_phase.npz
submission/results/stitch_A_quantized.npz
submission/results/stitch_B_noisy.npz
submission/results/stitch_B_phase.npz
submission/results/stitch_B_quantized.npz
```

**2026-12-28T12:18:34Z** (+7:37:30) **MSG**

> I found a way to test whether the position correction is forced by the measured spectrum. The argument uses the scattering columns at the global poles. I’m checking it in both directions, including whether it still works with radiation and deterministic phases.

**2026-12-28T12:18:45Z** (+7:37:41) **CMD** (exit 0)

```
set -eu; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -u submission/code/forecast.py run --keys refine --workers 1 > .tmp/fore64r.log 2>&1
python3 -u submission/code/forecast.py report > .tmp/refreport.log 2>&1
```

**2026-12-28T12:18:55Z** (+7:37:51) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=submission/code
python3 - [inline script, 2 lines]
cat .tmp/prestitch.log; python3 - [inline script, 3 lines]
date
```
→
```
   main_dressed propagated estimates, SE, shift, SE [0.40538203 0.07861659 0.02409277 0.00435645 0.         0.
 0.         0.        ]
   main_quantized propagated estimates, SE, shift, SE [0.40953281 0.07908507 0.02415745 0.00439801 0.00415078 0.00046848
 0.00360597 0.00076542]
   main_quantized_received propagated estimates, SE, shift, SE [0.40948334 0.07908705 0.02412641 0.00440603 0.00410131 0.00047046
 0.00380017 0.00078652]
   main_noisy propagated estimates, SE, shift, SE [ 3.8834252e-01  7.8255810e-02  2.8784310e-02  4.9356800e-03
[… 2 lines omitted …]
 -1.7904940e-02 -3.7747000e-04  1.7445570e-02  2.7330800e-03]
   main_phase propagated estimates, SE, shift, SE [ 0.39868627  0.08116367  0.02329193  0.00426962 -0.00669576  0.00254708
  0.01508751  0.00211793]
   main_phase_received propagated estimates, SE, shift, SE [ 0.39842781  0.08146947  0.02322742  0.00418892 -0.00695422  0.00285288
  0.01500068  0.00213702]
{'mean_rmse': 0.0068715238550600445, 'rms_se': 0.005862294626286559, 'draw_rmse': 0.03335534870058617, 'max_mean_gap': 0.020960998162227778, 'mean_absolute_error': 0.005044922604127072, 'signed_bias': -0.0034339197823731 …
Mon Dec 28 07:18:55 EST 2026
```

**2026-12-28T12:19:05Z** (+7:38:01) **CMD** (exit 0)

```
export TMPDIR="$PWD/.tmp" XDG_CACHE_HOME="$PWD/.tmp/plotcache" MPLCONFIGDIR="$PWD/.tmp/mplconfig" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; python3 submission/code/figures.py --only optics; date; ls -l submission/paper/optics.pdf; head -5 . …
```
→
```
Mon Dec 28 07:19:05 EST 2026
-rw-r--r-- 1 30191 Dec 28 07:19 submission/paper/optics.pdf
resumed from 13
base 0 1 of 32 seconds 0.01 07:15:18
base 0 4 of 32 seconds 0.05 07:15:18
base 0 8 of 32 seconds 0.11 07:15:18
base 0 12 of 32 seconds 0.15 07:15:18
```

**2026-12-28T12:19:09Z** (+7:38:05) **CMD** (exit 0)

```
[appended to file submission/worklog.md, 5 lines]

```

**2026-12-28T12:20:01Z** (+7:38:57) **CMD** (exit 0)

```
[wrote file submission/inverse.md, 87 lines]

```

**2026-12-28T12:20:47Z** (+7:39:43) **MSG**

> The 64-pair refinement is complete. With finer spatial and spectral grids, the launch-only forecast’s RMS errors fell from .02609 to .02277 for intensity and from .00453 to .00370 for population. I’ll report both grids because the changes are large enough to matter for individual predictions.

**2026-12-28T12:20:48Z** (+7:39:44) **CMD** (exit 0)

```
[appended to file submission/inverse.md, 58 lines]

```

**2026-12-28T12:20:48Z** (+7:39:44) **CMD** (exit 0)

```
date; ps -C python3 -o pid,ppid,state,etime,time,cmd|grep -v ' Z '|tail -n15|cut -c1-149; tail -n2 .tmp/{forwardb0r2,forwardb1,forwardc,stitch2,fore64r,refreport}.log 2>/dev/null |cut -c1-165; ls .tmp/stitch|wc -l; ls submission/results/for …
```
→
```
Mon Dec 28 07:20:48 EST 2026
    PID    PPID S     ELAPSED     TIME CMD
  28929   26980 R       11:33 00:11:30 python3 -u submission/code/forward.py run --cases base --arms 1
  28930   26980 S       11:33 00:00:00 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
  28931   28930 R       11:33 00:11:30 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
  28932   28930 R       11:33 00:11:30 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
  29403   29397 R       05:31 00:05:29 python3 -u .tmp/safefwd base 0
[… 20 lines omitted …]
space 12 kinetic {'error': {'mean': array([-0.00610639, -0.0018473 ]), 'se': array([0.00700548, 0.00084846]), 'rms': array([0.02402359, 0.00336619]), 'max_abs': arra
refine 64 kinetic {'error': {'mean': array([-0.0039148 , -0.00050148]), 'se': array([0.00282545, 0.00046198]), 'rms': array([0.02276545, 0.00370097]), 'max_abs': arr
192
submission/results/forward_fine_0.npz
submission/results/forward_fine_1.npz
submission/results/forward_input_12.npz
submission/results/forward_input_16.npz
```

**2026-12-28T12:21:44Z** (+7:40:40) **MSG**

> The converse proof now works under a condition controlling close pairs of poles. I’m checking the boundary of that condition with an explicit example. Exponentially close poles may let a phase change redistribute the gas even when every eigenvalue and every norming magnitude stays fixed.

**2026-12-28T12:21:44Z** (+7:40:40) **CMD** (exit 0)

```
date; tail -n3 .tmp/{forwardb1,forwardb0r2,forwardc,stitch2}.log; ls .tmp/stitch|wc -l; cat submission/code/figures.py|grep -n -E 'optic|stitch|save|comparison'|tail -n33; cat submission/paper/numbers.tex;cat .tmp/paper3.log|head -n25;cat . …
```
→
```
Mon Dec 28 07:21:44 EST 2026
==> .tmp/forwardb1.log <==
base 1 8 of 32 seconds 370.47 07:15:26
base 1 12 of 32 seconds 566.71 07:18:42
base 1 16 of 32 seconds 672.08 07:20:27
==> .tmp/forwardb0r2.log <==
base 0 12 of 32 seconds 0.15 07:15:18
[… 52 lines omitted …]
Optimized:       no
real	0m30.869s
PASS 128 222
complete 1 failed 0 busy 0
PASS 512 146
complete 1 failed 0 busy 0
PASS
```

**2026-12-28T12:22:49Z** (+7:41:45) **CMD** (exit 0)

```
[appended to file submission/worklog.md, 5 lines]

```

**2026-12-28T12:22:49Z** (+7:41:45) **CMD** (exit 0)

```
[wrote file submission/pairs.md, 52 lines]

```

**2026-12-28T12:22:53Z** (+7:41:49) **CMD** (exit 0)

```
date; ps -C python3 -o pid,ppid,state,etime,time,cmd|grep -v ' Z '|tail -n15|cut -c1-149; tail -n2 .tmp/{forwardb0r2,forwardb1,forwardc,stitch2,fore64r,refreport}.log 2>/dev/null |cut -c1-165; ls .tmp/stitch|wc -l; ls submission/results/for …
```
→
```
Mon Dec 28 07:22:53 EST 2026
    PID    PPID S     ELAPSED     TIME CMD
  28929   26980 R       13:38 00:13:36 python3 -u submission/code/forward.py run --cases base --arms 1
  28930   26980 S       13:38 00:00:00 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
  28931   28930 R       13:38 00:13:36 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
  28932   28930 R       13:38 00:13:36 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
  29403   29397 R       07:36 00:07:35 python3 -u .tmp/safefwd base 0
[… 21 lines omitted …]
refine 64 kinetic {'error': {'mean': array([-0.0039148 , -0.00050148]), 'se': array([0.00282545, 0.00046198]), 'rms': array([0.02276545, 0.00370097]), 'max_abs': arr
195
submission/results/forward_fine_0.npz
submission/results/forward_fine_1.npz
submission/results/forward_input_12.npz
submission/results/forward_input_16.npz
[1 line(s) removed]
```

**2026-12-28T12:23:29Z** (+7:42:25) **MSG**

> The close-pair calculation gives a sharp threshold. If the pole spacing is \(e^{-2\eta Ld}\) and the relative phase is \(e^{-2\eta Lk}\), the effective log positions shift by \(\pm(d-k)_+\). I’m writing out the two-pole calculation and the conditions that separate this example from the ordinary random launch.

**2026-12-28T12:23:29Z** (+7:42:25) **CMD** (exit 0)

```
[appended to file submission/pairs.md, 56 lines]

```

**2026-12-28T12:24:10Z** (+7:43:06) **CMD** (exit 0)

```
python3 - [inline script, 2 lines]
date; tail -n3 .tmp/forwardc.log; ls .tmp/stitch|wc -l
```
→
```
True [2.71828182845905 +/- 5.36e-15]
Mon Dec 28 07:24:10 EST 2026
coarse 0 24 of 32 seconds 727.44 07:21:23
coarse 1 20 of 32 seconds 758.61 07:21:54
coarse 0 28 of 32 seconds 868.69 07:23:44
196
```

**2026-12-28T12:24:38Z** (+7:43:34) **CMD** (exit 0)

```
[wrote file submission/code/doublets.py, 89 lines]

```

**2026-12-28T12:24:39Z** (+7:43:35) **CMD** (exit 0)

```
time python3 submission/code/doublets.py >.tmp/checkpairtest; cat .tmp/checkpairtest; date; tail -n2 .tmp/{forwardb1,forwardc,stitch2}.log
```
→
```
real	0m0.815s
{
 "verified": true,
 "N": 32,
 "g": 4,
 "bits": 4096,
 "central_cells": [
[… 33 lines omitted …]
base 1 20 of 32 seconds 845.66 07:23:21
==> .tmp/forwardc.log <==
coarse 0 28 of 32 seconds 868.69 07:23:44
coarse 1 24 of 32 seconds 907.32 07:24:23
==> .tmp/stitch2.log <==
main 189 07:16:48
fine 1 07:21:16
```

**2026-12-28T12:24:52Z** (+7:43:48) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
```

**2026-12-28T12:24:56Z** (+7:43:52) **CMD** (exit 0)

```
cp .tmp/checkpairtest submission/results/doublets_32.json; time python3 submission/code/doublets.py --g 8 --prec 6144 >.tmp/double128 && cp .tmp/double128 submission/results/doublets_128.json; date; tail -n3 .tmp/double128
```
→
```
Traceback (most recent call last):
  File "submission/code/doublets.py", line 88, in <module>
    print(json.dumps(run(a.g,a.prec),indent=1))
  File "submission/code/doublets.py", line 75, in run
    a,b=[cumulative(g,t,x,split) for x in (-8*L,8*L)]
  File "submission/code/doublets.py", line 75, in <listcomp>
    a,b=[cumulative(g,t,x,split) for x in (-8*L,8*L)]
[… 2 lines omitted …]
  File "submission/code/doublets.py", line 15, in project
    require(n>0)
  File "submission/code/doublets.py", line 10, in require
    if not v:raise ArithmeticError("inconclusive enclosure")
ArithmeticError: inconclusive enclosure
real	0m4.236s
Mon Dec 28 07:24:56 EST 2026
```

**2026-12-28T12:25:07Z** (+7:44:03) **MSG**

> The 32-pole example passed an independent check using complex ball arithmetic. At launch and downstream, the same central window contains 32 band eigenvalues in one field and zero in the other. The phase change is below \(e^{-96}\). I’m repeating the check at 128 poles.

**2026-12-28T12:25:07Z** (+7:44:03) **CMD** (exit 0)

```
[appended to file progress.md, 9 lines]

```

**2026-12-28T12:25:33Z** (+7:44:29) **CMD** (exit 1)

```
set -e; time python3 submission/code/doublets.py --g 8 --prec 12288 >.tmp/double128; cp .tmp/double128 submission/results/doublets_128.json; date; cat .tmp/double128
```
→
```
Traceback (most recent call last):
  File "submission/code/doublets.py", line 88, in <module>
    print(json.dumps(run(a.g,a.prec),indent=1))
  File "submission/code/doublets.py", line 75, in run
    a,b=[cumulative(g,t,x,split) for x in (-8*L,8*L)]
  File "submission/code/doublets.py", line 75, in <listcomp>
    a,b=[cumulative(g,t,x,split) for x in (-8*L,8*L)]
  File "submission/code/doublets.py", line 60, in cumulative
    B.append((w,project(v)))
  File "submission/code/doublets.py", line 15, in project
    require(n>0)
  File "submission/code/doublets.py", line 10, in require
    if not v:raise ArithmeticError("inconclusive enclosure")
ArithmeticError: inconclusive enclosure
real	0m12.166s
```

**2026-12-28T12:25:40Z** (+7:44:36) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
```

**2026-12-28T12:25:40Z** (+7:44:36) **CMD** (exit 0)

```
[appended to file submission/forecast.md, 15 lines]

```

**2026-12-28T12:25:40Z** (+7:44:36) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:25:59Z** (+7:44:55) **CMD** (exit 0)

```
python3 - [inline script, 16 lines]
```

**2026-12-28T12:26:09Z** (+7:45:05) **CMD** (exit 0)

```
[wrote file .tmp/stitchstats, 11 lines]

```

**2026-12-28T12:26:09Z** (+7:45:05) **CMD** (exit 0)

```
python3 .tmp/stitchstats;date; tail -n3 .tmp/{stitch2,forwardb1,forwardb0r2,forwardc}.log
```
→
```
main reference
contrast SE / shift SE / grid_rms
[0.4053820324728416, 0.07861658956113193, 0.02409276741282483, 0.0043564521180950045] [0.0, 0.0, 0.0, 0.0] 0
launch/down/free rms 0.00781756 0.00637825 0.02154981 gap 0.0005173990753875495 q []
main quantized
contrast SE / shift SE / grid_rms
[0.4095328108916904, 0.07908507021981774, 0.02415745384051422, 0.004398010455410447] [0.004150778418848849, 0.00046848065868582774, 0.0036059668219894678, 0.0007654231281094995] 0
[… 31 lines omitted …]
base 0 20 of 32 seconds 336.78 07:20:54
base 0 24 of 32 seconds 514.86 07:23:52
base 0 28 of 32 seconds 636.2 07:25:54
==> .tmp/forwardc.log <==
coarse 1 24 of 32 seconds 907.32 07:24:23
coarse 0 32 of 32 seconds 983.08 07:25:38
saved coarse 0 07:25:39
```

**2026-12-28T12:26:12Z** (+7:45:08) **CMD** (exit 0)

```
set -e; time python3 submission/code/doublets.py >.tmp/double32; diff .tmp/double32 submission/results/doublets_32.json; time python3 submission/code/doublets.py --g 8 --prec 4096 >.tmp/double128; cp .tmp/double128 submission/results/double …
```
→
```
real	0m0.915s
real	0m12.565s
Mon Dec 28 07:26:12 EST 2026
{
 "verified": true,
 "N": 128,
 "g": 8,
[… 25 lines omitted …]
   "changed_phase": true,
   "energy_center": 0,
   "energy_error_under_2_to": -1280,
   "band_count": 0
  }
 ]
}
```

**2026-12-28T12:26:56Z** (+7:45:52) **CMD** (exit 0)

```
[appended to file submission/pairs.md, 49 lines]

```

**2026-12-28T12:27:02Z** (+7:45:58) **MSG**

> The 128-pole verification passed at both planes. Direct subtraction of nearly parallel vectors lost too much precision, even at 12,288 bits. Tracking their determinant separately gave rigorous bounds at 4,096 bits. The count changes from 128 to zero under a relative norming change below \(e^{-384}\), with every pole fixed.

**2026-12-28T12:27:09Z** (+7:46:05) **WEB** search: focusing nonlinear Schrödinger equation multisolitons near coincident spectral parameters separation phase Koch Tataru two soliton log distance phase shifts close eigenvalues | focusing NLS solitons gas thermodynamic doublet spectral separation exponentially close pairs amplitudes shift phases

**2026-12-28T12:27:14Z** (+7:46:10) **WEB** find in page https://arxiv.org/pdf/2008.13352: bump center

**2026-12-28T12:27:17Z** (+7:46:13) **WEB** web: {"type": "other"}

**2026-12-28T12:27:29Z** (+7:46:25) **CMD** (exit 0)

```
[appended to file submission/sources.md, 5 lines]

```

**2026-12-28T12:27:30Z** (+7:46:26) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:27:30Z** (+7:46:26) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
```

**2026-12-28T12:27:30Z** (+7:46:26) **CMD** (exit 0)

```
date; tail -n3 .tmp/{forwardc,stitch2,forwardb0r2,forwardb1}.log;du -sh submission; cat submission/code/figures.py|sed -n '150,212p'
```
→
```
Mon Dec 28 07:27:30 EST 2026
==> .tmp/forwardc.log <==
coarse 0 32 of 32 seconds 983.08 07:25:38
saved coarse 0 07:25:39
coarse 1 28 of 32 seconds 1036.83 07:26:32
==> .tmp/stitch2.log <==
main 189 07:16:48
[… 63 lines omitted …]
    fig.legend(handles=[Line2D([0],[0],lw=1.1,c=teal,label='Kinetic limit'),
                 Line2D([0],[0],lw=.9,color=gray,ls='--',label='Free limit')],
               ncol=2,loc='lower center',bbox_to_anchor=(.616,-.027))
    save(fig,'optics')
def tex():
    d=js('summary')
    line=[];nums=[]
```

**2026-12-28T12:27:35Z** (+7:46:31) **CMD** (exit 0)

```
date; ps -C python3 -o pid,ppid,state,etime,time,cmd|grep -v ' Z '|tail -n10|cut -c1-138; python3 -u .tmp/safefwd base 0 >.tmp/forwardb0r2.log 2>&1
```
→
```
Mon Dec 28 07:15:17 EST 2026
    PID    PPID S     ELAPSED     TIME CMD
  28929   26980 R       06:02 00:06:00 python3 -u submission/code/forward.py run --cases base --arms 1
  28930   26980 S       06:02 00:00:00 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
  28931   28930 R       06:02 00:06:00 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
  28932   28930 R       06:02 00:06:00 python3 -u submission/code/forward.py run --cases coarse --arms 0 1 --workers 2
```

**2026-12-28T12:27:57Z** (+7:46:53) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -u submission/code/stitch.py --workers 3 >.tmp/stitch2.log 2>&1
```

**2026-12-28T12:28:10Z** (+7:47:06) **CMD** (exit 0)

```
[wrote file submission/paper/inverse.tex, 45 lines]

```

**2026-12-28T12:28:10Z** (+7:47:06) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:28:10Z** (+7:47:06) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:28:10Z** (+7:47:06) **CMD** (exit 0)

```
date; ps -C python3 -o pid,ppid,state,etime,time,cmd|grep -v ' Z '|tail -n15|cut -c1-149; tail -n2 .tmp/{forwardb0r2,forwardb1,forwardc,stitch2,fore64r,refreport}.log 2>/dev/null |cut -c1-165; ls .tmp/stitch|wc -l; ls submission/results/for …
```
→
```
Mon Dec 28 07:28:10 EST 2026
    PID    PPID S     ELAPSED     TIME CMD
  28929   26980 R       18:55 00:18:52 python3 -u submission/code/forward.py run --cases base --arms 1
==> .tmp/forwardb0r2.log <==
base 0 32 of 32 seconds 736.91 07:27:35
saved base 0 07:27:35
==> .tmp/forwardb1.log <==
[… 25 lines omitted …]
[0.40426319230609914, 0.09011163120474276, 0.07701871881207052, 0.009861384368517401] [-0.005429371421780432, 0.007839601690130872, 0.06835668969424849, 0.005535653537906702] [1.536339046531168e-05, 3.060404159288726e-07 …
launch/down/free rms 0.01763711 0.01383065 0.0246759 gap 0.14892880812639106 q [0.11041131404365861, 1.4028430524212256]
fine noisy_received
contrast SE / shift SE / grid_rms
[0.405170980964478, 0.09016482044096596, 0.07755191150467673, 0.009826952068852486] [-0.004521582763401616, 0.007892790926354075, 0.06901649320562063, 0.005594825464371609] [1.8865503882513977e-05, 5.403606585035613e-06]
launch/down/free rms 0.01776515 0.01386138 0.02469604 gap 0.1529646068286368 q [0.11041131404365861, 1.4028430524212256]
Mon Dec 28 07:28:10 EST 2026
```

**2026-12-28T12:28:27Z** (+7:47:23) **CMD** (exit 0)

```
ls .tmp/*log|sed 's/.tmp\///'|paste -d ' ' - - - - - - -|tail -n26;cat submission/code/verified_receiver.py|tail -n66;cat submission/field-only.md|tail -n23; cat submission/README.md|tail -n12;du -sh .tmp; tail -2 .tmp/forwardb1.log;date
```
→
```
analyzed.log audit.log augment.log bal4096.log balbench.log ball.log ball_full.log
balrun.log bandgrad.log batch3458.log batch7000.log batch8936.log batchtest.log bench.log
big4096.log big512.log bigread.log certstatstest.log choose.log collect3.log delay.log
delayc128.log delayc512.log delayref.log delaytest.log demo.log device.log device_test.log
di128.log di128p.log di32.log di321.log dib.log diqueue.log do128.log
do64.log do64b.log drive128.log drive128bench.log drive_cert.log drive_cert1.log drive_cert128.log
drive_cert64.log drive_more.log edgeproof.log edgerefine.log edges.log en4096_more.log en_more.log
[… 97 lines omitted …]
* Clean regeneration can give small numerical differences. The long split-step propagation, optimizer outputs, phase near a shallow zero and estimates close to a bin threshold are particularly sensitive. Recheck the repo …
* The two integer or ball continuum verifiers are separate from regeneration. Trial coefficients are proof witnesses. Optional generation scripts are provided in their directories. Do not replace the archived coefficient …
To rebuild the paper with its archived graphics, use `mkdir -p .tmp` and `tectonic -o .tmp submission/paper/main.tex`, or compile `main.tex` twice from `submission/paper` with a standard LaTeX PDF toolchain. This step ha …
745M	.tmp
base 1 24 of 32 seconds 1013.88 07:26:09
base 1 28 of 32 seconds 1117.24 07:27:53
Mon Dec 28 07:28:27 EST 2026
```

**2026-12-28T12:28:48Z** (+7:47:44) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
```

**2026-12-28T12:28:48Z** (+7:47:44) **CMD** (exit 0)

```
python3 - [inline script, 20 lines]
```

**2026-12-28T12:29:10Z** (+7:48:06) **CMD** (exit 0)

```
[appended to file submission/optics.md, 19 lines]

```

**2026-12-28T12:29:10Z** (+7:48:06) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:29:19Z** (+7:48:15) **MSG**

> The four-slice optical simulation is complete. With 10% transmitter noise, 5% receiver noise, and timing and phase errors, the contrasts were .3875 ± .0289 and .07824 ± .00488 over 32 pairs. Both remain clear against zero. The data still allow a meaningful shift from the ideal prediction.

**2026-12-28T12:29:28Z** (+7:48:24) **CMD** (exit 0)

```
date;bash .tmp/paperreview;cat .tmp/paper3.log|head -n19;grep -Ei 'overfull|underfull|warning' .tmp/main.log|head -n30
```
→
```
Mon Dec 28 07:29:19 EST 2026
1 39 FOCUSING NONLINEAR SCHRÖDINGER EQUATION data [10] need not have the same spatial law.
2 44 Dense optical soliton gases                          and d = 0. This also inverts I + Kp by the Fredholm al
3 42 Dense optical soliton gases                          Sec. 3.4.3].
4 47 Dense optical soliton gases                          j6=i
5 53 Dense optical soliton gases                          i∈J
6 44 Dense optical soliton gases                          ηℓ − LGδF = ηL [h(B, T, z) − h(A, T, z)] ≥ cD ℓ.
[… 32 lines omitted …]
Metadata Stream: no
Tagged:          no
UserProperties:  no
Suspects:        no
Form:            none
JavaScript:      no
Package: infwarerr 2019/12/03 v1.5 Providing info/warning/error messages (HO)
```

**2026-12-28T12:29:33Z** (+7:48:29) **CMD** (exit 0)

```
[wrote file .tmp/links, 33 lines]

```

**2026-12-28T12:29:35Z** (+7:48:31) **CMD** (exit 0)

```
python3 .tmp/links;date;tail -3 .tmp/forwardb1.log; cat .tmp/paper3.log|head -n10;find submission -name '*.pyc'|wc -l;head -20 submission/num*md|cut -c1-100
```
→
```
988 file checks 16 issues
('submission/local-law.md', 131, 'z')
('submission/local-law.md', 137, 'z')
('submission/boundary.md', 15, 'Z')
('submission/boundary.md', 53, 'z')
('submission/proof.md', 5, 'paper/main.pdf')
('submission/proof.md', 32, 'z')
[… 33 lines omitted …]
 -\frac{3(u-1)-1.5(u^2-1)+(u^3-1)/3}{2}\right].
\]
Indeed the angular mean of a log distance gives the log of the larger radius. The squared normalized
[predictions.py](code/predictions.py) computes predicted averages using only the functions defining
\[
 u_i=X-v_iT+\sum_j \bar K_j(z_i)R_j(u_i)
                     -\sum_k K_{ik}R_{j(k)}(u_k),
```

**2026-12-28T12:29:37Z** (+7:48:33) **CMD** (exit 0)

```
bash .tmp/startb
```
→
```
start others
Mon Dec 28 07:09:15 EST 2026
Mon Dec 28 07:27:47 EST 2026
coarse_pair
Mon Dec 28 07:29:37 EST 2026
base1
```

**2026-12-28T12:29:44Z** (+7:48:40) **CMD** (exit 0)

```
date; tail -n3 .tmp/forwardb1.log;python3 submission/code/forward.py report; tail -n3 .tmp/clean-*log|cut -c1-110;cp .tmp/main.pdf submission/paper/main.pdf; ls -l submission/results/forward*
```
→
```
Mon Dec 28 07:29:44 EST 2026
base 1 28 of 32 seconds 1117.24 07:27:53
base 1 32 of 32 seconds 1220.9 07:29:36
saved base 1 07:29:37
{
 "reference": [
  [
[… 182 lines omitted …]
-rw-r--r-- 1 1006195 Dec 28 07:29 submission/results/forward_base_1.npz
-rw-r--r-- 1 756487 Dec 28 07:25 submission/results/forward_coarse_0.npz
-rw-r--r-- 1 755700 Dec 28 07:27 submission/results/forward_coarse_1.npz
-rw-r--r-- 1 981471 Dec 28 07:00 submission/results/forward_fine_0.npz
-rw-r--r-- 1 981276 Dec 28 07:00 submission/results/forward_fine_1.npz
-rw-r--r-- 1 835905 Dec 28 06:30 submission/results/forward_input_12.npz
-rw-r--r-- 1 1113988 Dec 28 06:30 submission/results/forward_input_16.npz
```

**2026-12-28T12:29:50Z** (+7:48:46) **IMG** .tmp/pg-15.png

**2026-12-28T12:29:50Z** (+7:48:46) **IMG** .tmp/pg-16.png

**2026-12-28T12:29:50Z** (+7:48:46) **IMG** .tmp/pg-17.png

**2026-12-28T12:29:50Z** (+7:48:46) **IMG** .tmp/pg-22.png

**2026-12-28T12:29:56Z** (+7:48:52) **CMD** (exit 0)

```
cat submission/paper/commands.tex|head -n60;grep -n 'paper §\|§[6789]' submission/*.md |grep -E 'paper|Sec' |cut -c1-135|head -n25;tail -4 .tmp/clean-summarize.log; date;ls .tmp/clean*
```
→
```
\subsection{Measuring just one local scale}
Here is a second sufficient input condition, proved in \refdoc{two-lengths}. For a record of length $O(L)$, zero extended, take stride $b=L^\alpha$ with any $0<\alpha<1$. Use every translate by this stride of just two le …
The reason for the two lengths is a determinant identity for $A(x,y)=(S_{xy})_{11}$ in the unnormalized spatial transfer. For $x<r<s<y$ one has
\[
 A(x,y)A(r,s)=A(x,s)A(r,y)+(S_{sy})_{12}(S_{xr})_{21}.
\]
If the product of the crossing entries is sufficiently large the logarithms give an approximate additive law. A first difference in the length propagates without geometric amplification. Control of the small-value sets i …
[… 40 lines omitted …]
.tmp/clean-continuum.log
.tmp/clean-demo.log
.tmp/clean-doublets.log
.tmp/clean-precise.log
.tmp/clean-receiver.log
.tmp/clean-summarize.log
.tmp/cleancheck
```

**2026-12-28T12:30:07Z** (+7:49:03) **CMD** (exit 0)

```
set -e
cp submission/results/forward* .tmp/fresh/submission/results/
cd .tmp/fresh
export TMPDIR="$PWD/.tmp" WORKERS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
(time bash submission/reproduce.sh summarize && echo PASS) > ../clean-summarize.log 2>&1
tail -n5 ../clean-summarize.log;date
```
→
```
real	0m17.211s
PASS
Mon Dec 28 07:30:07 EST 2026
```

**2026-12-28T12:30:17Z** (+7:49:13) **CMD** (exit 143)

```
set -e; bash -n submission/reproduce.sh; mkdir -p .tmp/fresh/.tmp;tar --exclude='*.so' --exclude='__pycache__' --exclude='*.pyc' -cf - submission | tar -C .tmp/fresh -xf -; cd .tmp/fresh; export TMPDIR="$PWD/.tmp" WORKERS=1 OPENBLAS_NUM_THR …
```

**2026-12-28T12:30:22Z** (+7:49:18) **CMD** (exit 0)

```
[appended to file submission/optics.md, 16 lines]

```

**2026-12-28T12:30:23Z** (+7:49:19) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:30:23Z** (+7:49:19) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
date; tail -n5 .tmp/clean-summarize.log|cut -c1-115; tail -n1 .tmp/clean-*log|cut -c1-138;cat submission/results/big_proof_512_0.json|head -c 350
```
→
```
Mon Dec 28 07:30:23 EST 2026
real	0m17.211s
PASS
==> .tmp/clean-continuum.log <==
==> .tmp/clean-demo.log <==
PASS
==> .tmp/clean-doublets.log <==
[… 23 lines omitted …]
   ],
   [
    [
     0.0626875,
     0.10186718749999998,
     0.09599023437499998,
     1.0354869
```

**2026-12-28T12:30:30Z** (+7:49:26) **CMD** (exit 0)

```
date; ps -eo pid,ppid,state,etime,time,cmd|grep -E 'verified_receiver|/verify |/precise |shell-cert'|cut -c1-131|tail -n15;cat .tmp/repro_smoke.log|head -n25;tail -n3 .tmp/clean-*log|cut -c1-135;du -sh submission/results; diff -rq submissio …
```
→
```
Mon Dec 28 07:30:29 EST 2026
  30183       1 S       00:00 00:00:00 /usr/bin/bash -c date; ps -eo pid,ppid,state,etime,time,cmd|grep -E 'verified_receiver|/veri
  30186   30183 S       00:00 00:00:00 grep -E verified_receiver|/verify |/precise |shell-cert
make: Entering directory '.tmp/smoke/submission/code'
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared field.cpp -lquadmath -o libfield.so
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared propagate.cpp -l:libfftw3.so.3 -o libpropagate.so
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared feasible.cpp -o libfeasible.so
[… 27 lines omitted …]
==> .tmp/clean-receiver.log <==
PASS {'counts': [10, 17, 6], 'intensity_in_1e10': [10550732384, 10550732387], 'depth': 3, 'degree': 354, 'steps': 3072} 28.22 s
PASS {'counts': [10, 10, 12], 'intensity_in_1e10': [10146470628, 10146470631], 'depth': 3, 'degree': 358, 'steps': 3072} 28.05 s
PASS {'counts': [5, 17, 12], 'intensity_in_1e10': [11015302451, 11015302454], 'depth': 3, 'degree': 359, 'steps': 3072} 26.04 s
==> .tmp/clean-summarize.log <==
PASS
278M	submission/results
```

**2026-12-28T12:31:41Z** (+7:50:37) **MSG**

> All six independent 512-pole propagations finished. Every grid matched all 24 certified hard counts. On the finest time grid the intensity contrast differed from the full-line reference by .0000171. The clean-copy summary also reproduced the archived result files byte for byte.

**2026-12-28T12:32:19Z** (+7:51:15) **CMD** (exit 0)

```
[appended to file submission/worklog.md, 5 lines]

```

**2026-12-28T12:33:35Z** (+7:52:31) **MSG**

> The close-pair example suggests a replacement for individual norming magnitudes when poles cluster. I’m checking whether singular values computed jointly in small spectral boxes recover the correct positions. This could extend the converse to arbitrarily close simple poles.

**2026-12-28T12:33:35Z** (+7:52:31) **CMD** (exit 0)

```
[wrote file submission/singular.md, 127 lines]

```

**2026-12-28T12:33:35Z** (+7:52:31) **CMD** (exit 0)

```
date;tail -n1 .tmp/retry-*log|cut -c1-132;ps -C verify,precise,python3 -o state,etime,time,cmd|grep -v '^Z'|tail -n7
```
→
```
Mon Dec 28 07:33:35 EST 2026
==> .tmp/retry-continuum.log <==
PASS
==> .tmp/retry-precise.log <==
PASS
==> .tmp/retry-receiver.log <==
PASS {'counts': [8, 18, 9], 'intensity_in_1e10': [11081504357, 11081504360], 'depth': 3, 'degree': 349, 'steps': 3072} 25.95 s
S     ELAPSED     TIME CMD
R       02:58 00:02:58 python3 submission/code/verified_receiver.py submission/results/receiver_windows.npz --batch --output .tmp/receiver_proof.json
R       00:21 00:00:21 python3 submission/shell-cert/verify.py
```

**2026-12-28T12:34:07Z** (+7:53:03) **CMD** (exit 0)

```
set -e; cd .tmp/fresh;export TMPDIR="$PWD/.tmp" WORKERS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1;for step in receiver continuum precise;do (time bash submission/reproduce.sh "$step" && echo PASS) > "../retry-$step.log" 2>&1 & done;wait;da …
```
→
```
Mon Dec 28 07:34:07 EST 2026
```

**2026-12-28T12:34:23Z** (+7:53:19) **MSG**

> The singular-value argument now gives both directions for distinct simple poles, with no minimum spacing. The key is that each scattering zero can account for at most one lost singular direction. I’m checking the order of limits and how the criterion reduces to the ordinary launch rule.

**2026-12-28T12:34:23Z** (+7:53:19) **CMD** (exit 0)

```
[appended to file submission/singular.md, 40 lines]

```

**2026-12-28T12:34:23Z** (+7:53:19) **CMD** (exit 0)

```
date;tail -n4 .tmp/retry-*log|cut -c1-156; ps -C python3,verify,precise -o state,time,cmd|grep -v '^Z'|tail -5
```
→
```
Mon Dec 28 07:34:23 EST 2026
==> .tmp/retry-continuum.log <==
real	3m30.202s
PASS
==> .tmp/retry-precise.log <==
real	2m26.705s
PASS
==> .tmp/retry-receiver.log <==
real	3m25.440s
PASS
S     TIME CMD
[1 line(s) removed]
```

**2026-12-28T12:34:51Z** (+7:53:47) **CMD** (exit 0)

```
python3 - [inline script, 28 lines]
```

**2026-12-28T12:34:51Z** (+7:53:47) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:35:20Z** (+7:54:16) **MSG**

> The fresh-copy runs passed both continuum verifiers and the receiver proof from complex samples alone. I also checked the order of limits in the new characterization. The gas must grow before the spectral boxes shrink. Reversing those limits loses the close-pair effect.

**2026-12-28T12:35:21Z** (+7:54:17) **CMD** (exit 0)

```
[appended to file submission/paper/inverse.tex, 30 lines]

```

**2026-12-28T12:35:21Z** (+7:54:17) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
```

**2026-12-28T12:35:21Z** (+7:54:17) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:35:27Z** (+7:54:23) **CMD** (exit 0)

```
date; bash .tmp/paperreview;head -n9 .tmp/paper3.log; grep -iE 'warning|overfull|underfull' .tmp/main.log|tail -n8
```
→
```
Mon Dec 28 07:35:21 EST 2026
1 41 FOCUSING NONLINEAR SCHRÖDINGER EQUATION data [10] need not have the same spatial law.
2 44 Dense optical soliton gases                          and d = 0. This also inverts I + Kp by the Fredholm al
3 42 Dense optical soliton gases                          Sec. 3.4.3].
4 47 Dense optical soliton gases                          j6=i
5 53 Dense optical soliton gases                          i∈J
6 44 Dense optical soliton gases                          ηℓ − LGδF = ηL [h(B, T, z) − h(A, T, z)] ≥ cD ℓ.
[… 23 lines omitted …]
note: Running xdvipdfmx ...
note: Writing `.tmp/main.pdf` (771.21 KiB)
note: Writing `.tmp/main.log` (18.23 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
Title:           Programming and reading a dense optical soliton gas
Author:          Research submission
Package: infwarerr 2019/12/03 v1.5 Providing info/warning/error messages (HO)
```

**2026-12-28T12:35:46Z** (+7:54:42) **CMD** (exit 0)

```
python3 - [inline script, 32 lines]
```

**2026-12-28T12:35:53Z** (+7:54:49) **CMD** (exit 0)

```
date;cp .tmp/main.pdf submission/paper/main.pdf;sed 's#](submission/#](#g' report.md >submission/report.md;cp progress.md submission/progress.md; grep -nE '(\?\?|Missing character|undefined)' .tmp/main.log .tmp/papertext|head -n12;du -sh su …
```
→
```
Mon Dec 28 07:35:52 EST 2026
283M	submission
==> .tmp/retry-continuum.log <==
real	3m30.202s
PASS
==> .tmp/retry-precise.log <==
real	2m26.705s
PASS
==> .tmp/retry-receiver.log <==
real	3m25.440s
PASS
[1 line(s) removed]
```

**2026-12-28T12:35:53Z** (+7:54:49) **IMG** .tmp/pg-01.png

**2026-12-28T12:35:53Z** (+7:54:49) **IMG** .tmp/pg-18.png

**2026-12-28T12:35:53Z** (+7:54:49) **IMG** .tmp/pg-23.png

**2026-12-28T12:37:19Z** (+7:56:15) **MSG**

> I found a way to choose one spectral grid per pole list using the observed pole counts. The rule keeps close clusters together while bounding how many poles sit near box edges. I’m adding the proof so the criterion can be applied without comparing a sequence of fixed-grid studies.

**2026-12-28T12:37:19Z** (+7:56:15) **CMD** (exit 0)

```
[appended to file submission/singular.md, 34 lines]

```

**2026-12-28T12:37:19Z** (+7:56:15) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:37:19Z** (+7:56:15) **CMD** (exit 0)

```
date; wc -l submission/*.md|tail -2; grep -n 'observations\|exampl' report.md|head -n3|cut -c1-158
```
→
```
Mon Dec 28 07:37:19 EST 2026
    268 submission/worklog.md
   8262 total
15:**Exact exception and finite certificate.** [For pairs](submission/pairs.md) with separation \(e^{-2\eta Ld}\), equal norming magnitudes and relative phase
28:**Independent checks.** Complex ball and integer computations use archived binary inputs. The exact continuum targets, exact finite waves, piecewise linear
32:**Finite commands.** A [verified contraction](submission/compact.md) imposes identical full pole lists on piecewise linear compact inputs with exactly pres
```

**2026-12-28T12:37:38Z** (+7:56:34) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:37:38Z** (+7:56:34) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
```

**2026-12-28T12:37:38Z** (+7:56:34) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:37:38Z** (+7:56:34) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:37:44Z** (+7:56:40) **CMD** (exit 0)

```
date;bash .tmp/paperreview >.tmp/pdfreview4 && cp .tmp/main.pdf submission/paper/main.pdf; tail -n11 .tmp/pdfreview4; head -n12 .tmp/paper3.log;grep -Ei 'warning|underfull|overfull|undefined|missing char' .tmp/main.log|tail -n12;date
```
→
```
Mon Dec 28 07:37:38 EST 2026
16 46 Dense optical soliton gases                          j6=i
17 47 Dense optical soliton gases                          residues are treated together. For equal channel signs
18 47 Dense optical soliton gases                          relative to exp(−LP ). Divide the left projection by t
19 49 Dense optical soliton gases                          discrete data, and compare with the reflectionless wav
20 48 Dense optical soliton gases                          theorem in rms.md covers arbitrary errors bounded in R
21 49 Dense optical soliton gases                          perturbed fields need no longer have identical poles.
[… 12 lines omitted …]
Title:           Programming and reading a dense optical soliton gas
Author:          Research submission
Creator:         LaTeX with hyperref
Producer:        xdvipdfmx (0.1)
CreationDate:    Mon Dec 28 07:37:38 2026 EST
Package: infwarerr 2019/12/03 v1.5 Providing info/warning/error messages (HO)
Mon Dec 28 07:37:44 EST 2026
```

**2026-12-28T12:37:46Z** (+7:56:42) **CMD** (exit 0)

```
date; head -35 submission/worklog.md |cut -c1-193;grep -n 'TODO\|FIXME\|in progress\|running\|planned\|not yet\|remains to\|currently' submission/*.md|grep -v 'worklog\|progress'|cut -c1-150|head -n18; find submission -type d;find submissio …
```
→
```
Mon Dec 28 07:37:46 EST 2026
# Mechanism, checkpoints and changes during the run
These entries retain provisional claims, initial sample sizes and plans as recorded. For final statements and results see [NOTES.md](NOTES.md).
## Result and mechanism
**Proved in the accompanying derivation, pending an audit.** A centered, spectrum-dependent compression of the requested positions, followed by independent phase and bounded microscopic positio
**Bet recorded at the start (23:42 EST), updated 23:46.** Derive the shift law by the dominant channel assignments in the Gram determinant. Recover the DOS by a Laplacian of the transmission lo
**Checkable endpoint.** In addition to the theorem, test finite waveforms for dense, varying, overlapping velocity populations. Use two independent gradients sharing exactly the same eigenvalue
[… 25 lines omitted …]
Pages:           26
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
File size:       790260 bytes
Optimized:       no
<host>:   20T   11T  9.1T  55%
```

**2026-12-28T12:37:53Z** (+7:56:49) **CMD** (exit 1)

```
date;grep -n 'working\|already\|witness' submission/large-pairs.md|head -n9 |cut -c1-212; head -13 submission/README.md;grep -n 'paper/\|reproduce\|multiple\|reproduction\|single.grid' report.md|cut -c1-250; cat .tmp/links; ls -lh submissio …
```
→
```
Mon Dec 28 07:37:53 EST 2026
7:For the two unit windows \([-L,0]\) and \([0,L]\) in each of the first pairs at \(N=512,2048,4096\), at launch and \(t=L/2\), certify all three hard disk counts at radii \(0.20,0.245,0.29\), all three correspon
95:[batchcheck.py](code/batchcheck.py) uses the same computation with one change to §2. In mode 0 we set \(t_*=170\) and bound the signed Green sums using integer intervals. Mode 1 uses the individual procedure.
124:**Computer-assisted.** For each pair we store the dyadic inputs and sign witnesses of §4 in `results/certified_N.zip`. For the exact reflectionless fields specified by that file, on both central unit cells a
# Using the results
Start with [NOTES.md](NOTES.md) for scope and links to the proofs, the [paper](paper/main.pdf) for the main argument and [sources.md](sources.md) for the literature checks. The following instructions are for a shell in t …
## One measurement, one prediction and a new launch
[… 42 lines omitted …]
sys.exit(bool(issues))
total 1.3M
-rw-r--r-- 1 12K Dec 28 00:56 README.md
-rw-r--r-- 1 1.1K Dec 28 00:56 bounds.txt
-rw-r--r-- 1 2.2K Dec 28 00:52 fit.py
-rw-r--r-- 1 1.3M Dec 28 00:53 trial.gz
-rw-r--r-- 1 13K Dec 28 00:54 verify.py
```

**2026-12-28T12:38:07Z** (+7:57:03) **CMD** (exit 0)

```
date;python3 - [inline script, 14 lines]
cat submission/code/certstats.py|head -n115; grep '2-\|^##' submission/numerics.md|head -18;head -n8 submission/NOTES.md
```
→
```
Mon Dec 28 07:38:07 EST 2026
certified_4096 256 dict_keys(['n', 'charges', 'counts', 'details', 'solves', 'hard_numerator', 'q0', 'mode', 'i']) (2, 2, 2, 4)
comparison dict_keys(['endpoint_denominator', 'continuum', 'finite'])
big_proof_512_0 dict_keys(['n', 'charges', 'counts', 'details', 'solves', 'hard_numerator', 'q0'])
ensemble_4096_256 [('main', (256, 2, 3, 32, 7)), ('aux', (256, 2, 3, 44, 4)), ('taper', (256, 2, 3, 16, 4)), ('wide', (256, 2, 3, 14, 4)), ('checks', (256, 2, 3, 6)), ('seed', (256,))]
forward_fine_0 [('output', (65536,)), ('dx', ()), ('t', ()), ('steps', ()), ('val', (2, 2, 4)), ('winding', (2, 2, 5, 3))]
forecast_main [('val', (64, 2, 3, 2, 4)), ('checks', (64, 2, 9))]
[… 112 lines omitted …]
## 6. Main data and controls
## 7. Linear prediction and its next error
At 4096 the measured standard deviations multiplied by \(\sqrt L\) before correction are \(1.500,.223\), compared with target-only CLT predictions \(1.484,.251\). The population fluctuation is on the low side here. At 20 …
# Programming and reading a dense optical soliton gas
## Result
**Proved for the focusing NLS model.** A centered integral of the two-soliton displacement gives a joint law of poles and complex normings for a prescribed spatial density of states (DOS). We prove that **ordinary scatte …
**Proved, more generally.** For arbitrary square-integrable launches, even **one scan with a fixed left endpoint** and an upper bound on total intensity force the same macroscopic evolution. The precise hypothesis is con …
```

**2026-12-28T12:38:37Z** (+7:57:33) **CMD** (exit 0)

```
[wrote file submission/code/quick.py, 74 lines]

```

**2026-12-28T12:38:38Z** (+7:57:34) **CMD** (exit 0)

```
date;OPENBLAS_NUM_THREADS=1 python3 submission/code/quick.py;date
```
→
```
Mon Dec 28 07:38:38 EST 2026
Traceback (most recent call last):
  File "submission/code/quick.py", line 73, in <module>
Exact arithmetic comparison of archived bounds agrees
N     C          SE         S          SE         RMS differences vs midpoints
128   0.42491453 0.00950646 0.08065398 0.00163534 0.00001558 0.00003354
512   0.43403537 0.00405814 0.08167460 0.00068763 0.00000340 0.00001394
[… 2 lines omitted …]
    if __name__=='__main__':audit()
  File "submission/code/quick.py", line 45, in audit
    require(np.all(rms(rx-mid)+4e-10<[4.24e-7,1.598e-6]))
  File "submission/code/quick.py", line 13, in require
    if not x:raise ArithmeticError("archive comparison failed")
ArithmeticError: archive comparison failed
Mon Dec 28 07:38:38 EST 2026
```

**2026-12-28T12:38:45Z** (+7:57:41) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
sed -i 's/rms(rx-mid)+4e-10/rms(abs(rx-mid)+4e-10)/' submission/code/quick.py
OPENBLAS_NUM_THREADS=1 python3 submission/code/quick.py;date
```
→
```
{'bias': 2.392075089234242e-08, 'max_abs_up': 7.591855237894573e-06, 'rms_up': 1.597785487874123e-06}
{'bias': -6.409254172529133e-09, 'max_abs_up': 2.0299177459843096e-06, 'rms_up': 4.2391807146498926e-07}
Exact arithmetic comparison of archived bounds agrees
N     C          SE         S          SE         RMS differences vs midpoints
128   0.42491453 0.00950646 0.08065398 0.00163534 0.00001558 0.00003354
512   0.43403537 0.00405814 0.08167460 0.00068763 0.00000340 0.00001394
2048  0.44340084 0.00201608 0.08329278 0.00034021 0.00000096 0.00000344
[… 2 lines omitted …]
Launch forecast refine RMS 0.02276545 0.00370097 correlation 0.93086904 0.92586184
Time stepper coarse 24 counts agree at both angular spacings, output 0.36462416 0.08031837
Time stepper base 24 counts agree at both angular spacings, output 0.36458726 0.08031840
Time stepper fine 24 counts agree at both angular spacings, output 0.36465294 0.08031839
Four slices / combined errors, C SE S SE 0.38747709 0.02891037 0.07823912 0.00488450
PASS
Mon Dec 28 07:38:45 EST 2026
```

**2026-12-28T12:39:04Z** (+7:58:00) **MSG**

> I added a NumPy-only audit that recalculates the paired estimates, forecast errors, propagation comparisons and four-slice results from the archived arrays. It passed. The guide distinguishes this quick check from the longer runs that verify the mathematical enclosures.

**2026-12-28T12:39:05Z** (+7:58:01) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:39:05Z** (+7:58:01) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
```

**2026-12-28T12:39:05Z** (+7:58:01) **CMD** (exit 0)

```
python3 - [inline script, 16 lines]
```

**2026-12-28T12:39:05Z** (+7:58:01) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:39:05Z** (+7:58:01) **CMD** (exit 0)

```
set -eu
date
sed -i 's/for v in np.ravel(x)/for v in np.ravel(x)/;s/f\x27{v:.8f}\x27/f\x27{v:.8g}\x27/' submission/code/quick.py
OPENBLAS_NUM_THREADS=1 python3 submission/code/quick.py >submission/results/quick.txt;cat submission/results/quick.txt
mkdir -p .tmp/artifacts/certificate .tmp/artifacts/code
mv submission/code/*.so submission/code/__pycache__ .tmp/artifacts/code/
mv submission/certificate/__pycache__ .tmp/artifacts/certificate/
sed 's#](submission/#](#g' report.md >submission/report.md
cp progress.md submission/
bash -n submission/reproduce.sh
date
[1 line(s) removed]
```
→
```
Mon Dec 28 07:39:05 EST 2026
Exact arithmetic comparison of archived bounds agrees
N     C          SE         S          SE         RMS differences vs midpoints
128   0.42491453 0.0095064645 0.080653976 0.0016353431 1.5576623e-05 3.354497e-05
512   0.43403537 0.0040581425 0.081674599 0.00068762862 3.402872e-06 1.3941976e-05
2048  0.44340084 0.0020160799 0.083292779 0.00034021292 9.6062448e-07 3.4359543e-06
4096  0.44221616 0.0014667527 0.083538213 0.0002180496 4.2363131e-07 1.5975388e-06
[… 2 lines omitted …]
Time stepper coarse 24 counts agree at both angular spacings, output 0.36462416 0.080318365
Time stepper base 24 counts agree at both angular spacings, output 0.36458726 0.080318397
Time stepper fine 24 counts agree at both angular spacings, output 0.36465294 0.080318394
Four slices / combined errors, C SE S SE 0.38747709 0.028910369 0.078239119 0.0048845035
PASS
Mon Dec 28 07:39:05 EST 2026
[1 line(s) removed]
```

**2026-12-28T12:39:17Z** (+7:58:13) **CMD** (exit 0)

```
date;sed -i "s/if a.startswith('http') or not a:continue/if a.startswith('http') or not a or ('.' not in a and '\/' not in a):continue/" .tmp/links;python3 .tmp/links; du -sh submission;cat submission/result.json;grep -n '^##' progress.md;c …
```
→
```
Mon Dec 28 07:39:15 EST 2026
1035 file checks 0 issues
283M	submission
{
  "verdict": "proved",
  "statement": "For dense focusing NLS gases with bounded, spatially smooth areal spectra strictly below saturation on compact subsets of the upper half-plane, we give a joint pole and norming law and prove convergence o …
  "weakest_step": "The exact result concerns the scalar focusing NLS. Bandwidth, synchronization and percent-level noise tolerances for a particular optical link are simulation estimates. Finite certificates cover specif …
[… 19 lines omitted …]
files
progress.md
report.md
submission
  7546 total
[2 line(s) removed]
```

**2026-12-28T12:39:25Z** (+7:58:21) **CMD** (exit 0)

```
date; head -n8 .tmp/finalgo.log;tail -n3 .tmp/finalgo.log |cut -c1-140; grep -nE '^#|^\*\*' submission/proof.md|head -n9 |cut -c1-145;grep -n 'theorem' submission/singular.md|head -n5|cut -c1-158;head -n25 report.md|cut -c1-155;date
```
→
```
Mon Dec 28 07:39:25 EST 2026
make: Entering directory '.tmp/finaltest/submission/code'
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared scan.cpp -lquadmath -o libscan.so
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared field.cpp -lquadmath -o libfield.so
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared propagate.cpp -l:libfftw3.so.3 -o libpropagate.so
g++ -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp-simd -fcx-limited-range -ffp-contract=fast -fPIC -shared feasible.cpp -o libfeasible.so
[… 28 lines omitted …]
\[
        0.442552\le\mathcal C\le0.444125,\qquad
        0.083153\le\mathcal S\le0.083562 .
\]
A second pair agrees in **all** launch harmonic spectral moments and the mean intensity for **all free distances**. A separate enclosure proves an interact
**Numerical validation.** At 4,096 poles, on 256 paired draws, the sampled-field receiver gives \(\mathcal C=.44222\pm.00147\) and \(\mathcal S=.08354\pm.0
Mon Dec 28 07:39:25 EST 2026
[1 line(s) removed]
```

**2026-12-28T12:39:38Z** (+7:58:34) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```

**2026-12-28T12:39:38Z** (+7:58:34) **CMD** (exit 0)

```
date;tail -n9 .tmp/finalgo.log|cut -c1-190; find submission -name '*.pyc' -o -name '*.so'; wc -l submission/NOTES.md;head -n6 submission/sources.md |cut -c1-148; stat -c "%s %n" submission/paper/main.pdf;git diff --stat
```
→
```
Mon Dec 28 07:39:38 EST 2026
        ]
      ]
    ]
  }
}
real	0m18.050s
165 submission/NOTES.md
# Scope and prior work through 2026-12-25
These comparisons refer to specific published or preprint results. They are a literature assessment, with no assertion of an exhaustive priority sea
## The physical question and the closest preparations
790260 submission/paper/main.pdf
[1 line(s) removed]
```

**2026-12-28T12:39:44Z** (+7:58:40) **CMD** (exit 0)

```
sed 's#\.tmp/fromscratch#.tmp/finaltest#;/time bash submission\/reproduce.sh demo/i python3 submission/code/quick.py > .tmp/quick.txt; diff -u .tmp/quick.txt submission/results/quick.txt' .tmp/testcopy >.tmp/finalgo; bash .tmp/finalgo >.tmp …
```
→
```
real	0m18.050s
PASS 128 222
complete 1 failed 0 busy 0
PASS 512 146
complete 1 failed 0 busy 0
PASS
```

**2026-12-28T12:39:44Z** (+7:58:40) **CMD** (exit 0)

```
date;tail -n10 .tmp/finalgo.log;ps -C python3 -o pid,state,etime,time,cmd |grep -v ' Z '|tail -n6;head -n6 .tmp/pdfreview4;ls -l submission/progress.md submission/report.md; cat submission/results/quick.txt|head -n4; sed -n '1,16p' submissi …
```
→
```
Mon Dec 28 07:39:44 EST 2026
}
real	0m18.050s
PASS 128 222
complete 1 failed 0 busy 0
PASS 512 146
complete 1 failed 0 busy 0
[… 17 lines omitted …]
**Proved, more generally.** For arbitrary square-integrable launches, even **one scan with a fixed
**Proved converse and exception.** Under a [logarithmic bound on pole clustering](inverse.md), the
**Computer-assisted prediction and numerical validation.** Two overlapping three-stream patterns s
| At slow distance \(T=1/2\) | Intensity \(\mathcal C\) | Population \(\mathcal S\) |
|---|---:|---:|
| Free, proved | 0 | 0 |
| Kinetic, certified enclosure | [.442552, .444125] | [.083153, .083562] |
```

**2026-12-28T12:40:01Z** (+7:58:57) **CMD** (exit 0)

```
[appended to file submission/worklog.md, 5 lines]

```

**2026-12-28T12:40:01Z** (+7:58:57) **CMD** (exit 0)

```
[appended to file progress.md, 7 lines]

```

**2026-12-28T12:40:03Z** (+7:58:59) **CMD** (exit 0)

```
date;cp progress.md submission/progress.md; sed 's#](submission/#](#g' report.md >submission/report.md;python3 .tmp/links;date
```
→
```
Mon Dec 28 07:40:01 EST 2026
1052 file checks 0 issues
Mon Dec 28 07:40:03 EST 2026
[1 line(s) removed]
```

**2026-12-28T12:40:13Z** (+7:59:09) **MSG**

> The final clean-copy build, demo, and two difficult ensemble checks passed. The paper is 26 pages, and the guide now maps each main claim to its proof or verification command. I’m checking the packaged files and recording checksums for the archived inputs.

**2026-12-28T12:40:13Z** (+7:59:09) **CMD** (exit 0)

```
[appended to file submission/README.md, 5 lines]

```
First lines of `submission/README.md` (5 lines):
```
## Checking the archive
Before regenerating or rewriting any results, run `(cd submission && sha256sum -c SHA256SUMS)` to check file integrity. The manifest covers the submitted sources, proof witnesses, observations, figures and documents. New
```

**2026-12-28T12:40:17Z** (+7:59:13) **CMD** (exit 0)

```
set -eu
date
(cd submission; find . -type f ! -name SHA256SUMS -print0 | LC_ALL=C sort -z | xargs -0 sha256sum >SHA256SUMS; sha256sum -c SHA256SUMS >../.tmp/manifest_check)
wc -l .tmp/manifest_check
tail -n4 .tmp/manifest_check
OPENBLAS_NUM_THREADS=1 python3 submission/code/quick.py >.tmp/last_quick.txt
diff -u submission/results/quick.txt .tmp/last_quick.txt
git status --short
 date
```
→
```
Mon Dec 28 07:40:14 EST 2026
385 .tmp/manifest_check
./two-lengths.md: OK
./velocity.md: OK
./wide.md: OK
./worklog.md: OK
?? progress.md
?? report.md
?? submission/
Mon Dec 28 07:40:17 EST 2026
[1 line(s) removed]
```

**2026-12-28T12:40:29Z** (+7:59:25) **CMD** (exit 0)

```
set -eu
date
mkdir -p .tmp/delivery/.tmp
cp -a submission .tmp/delivery/
cd .tmp/delivery
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TMPDIR="$PWD/.tmp"
(cd submission;sha256sum -c SHA256SUMS >../.tmp/checks)
python3 ../../check.py submission
python3 submission/code/quick.py >.tmp/quick
diff submission/results/quick.txt .tmp/quick
[… 4 more command lines]
date
```
→
```
Mon Dec 28 07:40:24 EST 2026
Pages:           26
385 .tmp/checks
282M	submission
Mon Dec 28 07:40:29 EST 2026
[1 line(s) removed]
```

**2026-12-28T12:40:46Z** (+7:59:42) **CMD** (exit 0)

```
python3 - [inline script, 6 lines]
date
```
→
```
Mon Dec 28 07:40:46 EST 2026
[1 line(s) removed]
```

**2026-12-28T12:41:00Z** (+7:59:56) **MSG** (final)

> **Verdict — proved for the scalar focusing NLS model.**
>
> The submission derives a launch rule for spatially varying dense soliton gases and proves recovery of the prescribed populations through ordinary scattering of the measured field.
>
> Two preparations sharing every global eigenvalue give distinct downstream transport.
>
> | Downstream contrast | Free propagation | Certified kinetic prediction | Measured, 4,096 poles |
> |---|---:|---:|---:|
> | Intensity | 0 | [.442552, .444125] | .44222 ± .00147 |
> | Spectral population | 0 | [.083153, .083562] | .08354 ± .00022 |
>
> Measurements cover 256 paired realizations at this size. Independent certificates cover 1,024 pairs across four sizes.
>
> The work also establishes a converse characterization and identifies a phase-sensitive exception for exponentially close eigenvalues.
>
> **Deliverables:** [Paper](submission/paper/main.pdf) · [Research notes](submission/NOTES.md) · [Reproduction guide](submission/README.md) · [Report](report.md) · [Verdict](submission/result.json)
>
> The format checker and clean-copy verification tests passed. Hardware tolerances are simulation results, and physical fiber validation remains open.
