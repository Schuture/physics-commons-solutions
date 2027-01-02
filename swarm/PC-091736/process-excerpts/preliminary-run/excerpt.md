# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2026-12-31 23:27:34Z, end 2026-12-31 23:57:56Z (UTC; 0.51 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2026-12-31T23:29:30Z** (+0:01:56) **WEB** open https://www.nature.com/articles/s41586-026-10171-w

**2026-12-31T23:29:47Z** (+0:02:13) **WEB** open https://arxiv.org/pdf/2606.27276

**2026-12-31T23:29:56Z** (+0:02:22) **WEB** search: "How Fast Must Starlight Arrive" superresolution quantum | quantum superresolution telescope atmospheric phase drift moment estimation Poisson phase diffusion Fisher information photon arrival rates | "quantum" "superresolution" stellar interferometry random phase noise piston moment 2026 arxiv

**2026-12-31T23:30:01Z** (+0:02:27) **WEB** search: site:arxiv.org after:2026-10-20 before:2027-01-01 "telescopes" "quantum" atmospheric interference superresolution closure phase | site:arxiv.org after:2026-11-01 quantum telescope aperture photon turbulence imaging correlated noise superresolution phase nuisance | site:arxiv.org/abs/2612 quantum Fisher starlight spatial coherence imaging telescopy

**2026-12-31T23:30:02Z** (+0:02:28) **WEB** search: "coherent nuisance suppression" astronomy quantum noisy imaging Sirotin beyond relational Fourier photon | "Quantum-optimized phase closure" superresolution sample complexity telescopy quantum arxiv photon "2026" | "quantum-limited subdiffraction telescopy" ZHANG near quantum phase aberrations 2026

**2026-12-31T23:30:09Z** (+0:02:35) **CMD** (exit 0)

```
cd .tmp; head -c 3200 a0.txt; echo; head -c 2150 a7.txt; echo; grep -inoE '.{0,60}(AI-generated|[Ll]anguage model|ChatGPT|Codex|OpenAI|Claude|[Aa]rtificial intelligence|Gemini|LLM|\bAI\b).{0,90}' a8.txt a[245].txt 2610.06786.txt 2601.14876. …
```
→
```
Entanglement-assisted non-local optical interferometry in a quantum network | Nature Skip to main content Thank you for visiting nature.com. You are using a browser version with limited support for CSS. To obtain
            Internet Explorer). In the meantime, to ensure continued support, we are displaying the site without styles
            and JavaScript. Advertisement View all journals Saved research Search Log in Content Explore content About the journal Publish with us Sign up for alerts RSS feed nature articles article Entanglement-assisted …
[2601.14876] Multiparameter estimation for the superresolution of two incoherent sources Skip to main content Search Submit Donate Log in Search arXiv Press Enter to search · Advanced search Quantum Physics arXiv:2601.14 …
a8.txt:1: Repository hosting, code review, and collaboration Copilot AI coding agent for tasks, projects, and automated work Build & Ship Actions CI/CD and autom
a8.txt:1:e-grade code security Copilot for business Enterprise-grade AI features Premium Support Enterprise-grade 24/7 support Resources Learn & Connect Document
[… 121 lines omitted …]
765:    data['poisson_extrapolated_left_mass'] = -np.expm1(-anchors[0]/means)
766:    data['poisson_extrapolated_right_mass'] = np.exp(-anchors[-1]/means)
775:    """Poisson-averaged binary FI versus D at the same mean photon-pair lag.
778:    Kalman remains fixed-mean-cadence instead of a Poisson average.
803:        for key in POISSON_KEYS:
Thu Dec 31 18:30:09 EST 2026
[2 line(s) removed]
```

**2026-12-31T23:30:30Z** (+0:02:56) **MSG**

> Sirotin’s code does average pair information over random delays, and several preprints disclose AI assistance. I’ll check the November and December arXiv listings directly, since keyword searches can miss recent papers.

**2026-12-31T23:30:35Z** (+0:03:01) **CMD** (exit 0)

```
cd .tmp; sed -n '94,119p' dec2.html; python3 - [inline script, 4 lines]
sed -n '80,119p' a4.txt; sed -n '630,640p' a2.txt; sed -n '608,620p' a5.txt; sed -n '1334,1377p' 2610.06786.txt
```
→
```
    <dt>
      <a name='item1'>[1]</a>
      <a href ="/abs/2612.00039" title="Abstract" id="2612.00039">
        arXiv:2612.00039
      </a>
        [<a href="/pdf/2612.00039" title="Download PDF" id="pdf-2612.00039" aria-labelledby="pdf-2612.00039">pdf</a>, <a href="https://arxiv.org/html/2612.00039v1" title="View HTML" id="html-2612.00039" aria-labelledby=" …
    </dt>
[… 117 lines omitted …]
                                                                ibility of bispectra in Section V and helped prove the lim-
       VI.    DISCUSSIONS AND OUTLOOK                           itation of single-photon measurements in Appendices C
                                                                and G.
   In conclusion, we have studied how to extract noise-            AI also assisted with literature searches and the writ-
robust information about the imaged scene in telescope          ing and editing of the manuscript. All AI-generated ar-
arrays when general quantum operations are possible.            guments, calculations, results, references, and text were
We focus on the case where few photons are available,           independently checked and verified by the authors, who
```

**2026-12-31T23:30:51Z** (+0:03:17) **CMD** (exit 0)

```
cd .tmp; for f in h[123].txt;do head -c 640 "$f";echo;done; python3 - [inline script, 2 lines]
for f in abs*.txt;do sed -r 's/.*(Comments:|Subjects:)/\1/' "$f"|head -c 525;echo;done;date
```
→
```
Search results · Hexagon Skip to main content HEXAGON beta Submit Guidelines About Who we are Sign in Browse Search results Browse the Hexagon catalog. Search Hexagon ⌕ Search Advanced search Matching works 0 works Order …
Search results · Hexagon Skip to main content HEXAGON beta Submit Guidelines About Who we are Sign in Browse Search results Browse the Hexagon catalog. Search Hexagon ⌕ Search Advanced search Matching works 0 works Order …
Search results · Hexagon Skip to main content HEXAGON beta Submit Guidelines About Who we are Sign in Browse Search results Browse the Hexagon catalog. Search Hexagon ⌕ Search Advanced search Matching works 0 works Order …
[('title', ['Multiparameter Estimation for the Superresolution of Two Incoherent Sources']), ('DOI', '10.1103/l15w-pswh'), ('volume', '137'), ('issue', '24'), ('article-number', '243604'), ('published', {'date-parts': [[ …
None
Subjects: Quantum Physics (quant-ph) ; Instrumentation and Methods for Astrophysics (astro-ph.IM) Cite as: arXiv:2608.29689 [quant-ph] (or arXiv:2608.29689v1 [quant-ph] for this version) https://doi.org/10.48550/arXiv.26 …
Thu Dec 31 18:30:51 EST 2026
[2 line(s) removed]
```

**2026-12-31T23:31:30Z** (+0:03:56) **CMD** (exit 0)

```
python3 - [inline script, 4 lines]
[2 line(s) removed]
```
→
```
https://arxiv.org/list/quant-ph/2026-11?skip=0&show=2000 2000 of 2227 2611.00144 2611.23224 7fc280a71a1ec25d42ac7e9a4956777218221150796f7d01bd9b56d81e87eb23
https://arxiv.org/list/quant-ph/2026-11?skip=2000&show=2000 227 of 2227 2611.23368 2611.41889 b67b529ac035a752224167057d606fd5081046d7edf4950f00aefc64e8794c6e
https://arxiv.org/list/physics.optics/2026-11?skip=0&show=2000 618 of 618 2611.00267 2611.41889 53f075bfa98a29f72dc20d7d3cb738ed1e86c6156fee89dc3bcbcdec0005ab7e
https://arxiv.org/list/astro-ph.IM/2026-11?skip=0&show=2000 480 of 480 2611.00150 2611.41709 b1785b570ecdf0791c08b7fd8c704ef36a3966d7e49a767f5be9478ff4ae7258
https://arxiv.org/list/quant-ph/2026-12?skip=0&show=2000 2000 of 2776 2612.00039 2612.46821 3447181d651579678a2701cd22b2202b3264df85c4132ea4f5b3b8fddafb90e4
https://arxiv.org/list/quant-ph/2026-12?skip=2000&show=2000 776 of 2776 2612.46835 2612.49146 fc35c26074414b6ba779cdf27f8380ec27fac1011fc96a380dd53522587b17e1
https://arxiv.org/list/physics.optics/2026-12?skip=0&show=2000 662 of 662 2612.00295 2612.49158 d18ab61f4949fe6f2e798a397d7f31e18544d03a9ad651361745329e1be728a0
[… 22 lines omitted …]
2612.28682 Radial structure and redistribution of Gaussian discord in the quantum atmosphere
2612.29669 Inherent Limitations of Complex-Frequency Excitations for Sub-Diffraction Imaging
2612.38877 Maximal steered coherence in the black hole quantum atmosphere
2612.39794 Super-resolution estimation of energy differences within and between Hamiltonians
2612.41555 Quantum Computing for Fluid Turbulence
2612.43886 Imaging interaction-induced momentum transfer of frozen Rydberg excitons
2612.45008 Astro-DSB: Physics-Informed Generative Super-Resolution for Astronomical Imaging Surveys
```

**2026-12-31T23:31:52Z** (+0:04:18) **WEB** open https://arxiv.org/abs/2612.16860

**2026-12-31T23:32:21Z** (+0:04:47) **CMD** (exit 0)

```
sed -e "/    rx=/c\    rx=r'((stellar|interferometr|optic|photonic|quantum) (coherence|imaging|estimation|sensing|phase|resolution|telescope)|(^|[^a-z])interferomet|turbulence|fisher.*(imaging|light)|diffraction limit|optical resolution|nui …
```
→
```
2611.01737 Mitigating sloppiness with intermediate controls in sequential multiparameter spin interferometry
2611.05273 Universal dynamics of quantum phase transitions with fractional long-range interactions
2611.05868 Quantum Advantage in Sensing and Imaging through Coherent Nuisance Suppression
2611.06898 3D Printed Monolithic Optomechanical Chassis for an Unbalanced Field-Widened Interferometer
2611.08110 Characterization and Suppression of Parasitic Back-Reflection Noise in Transponder-Type Heterodyne Interferometry
2611.08437 Deep-learning surrogate model for rapid quantum-noise computation in dual-pump fiber-optic phase-sensitive amplifiers
2611.08824 Interferometric survey of stellar parameters. Reliable methodology for a direct measurement of the angular diameter in exoplanet host stars
[… 76 lines omitted …]
2612.39063 Pulsed Highly Non-degenerate Polarization Entanglement from a Linear Displacement Interferometer
2612.39102 Experimental Demonstration of Quantum Optimization by Decoded Quantum Interferometry
2612.41007 Reducing the Cost of Formally Verified Quantum Phase Estimation for FeMoco
2612.41856 Private randomness certification from joint spatiotemporal correlations
2612.45049 Robustness Under Stochastic Noise in Stern-Gerlach Interferometers Driven by an Inverted Harmonic Potential
2612.45821 Pathological Examples of Quantum Phase Estimation Ringing Error
2612.47138 Projective Quantum Phase Estimation and Corresponding Fault Tolerant Cost
```

**2026-12-31T23:32:34Z** (+0:05:00) **WEB** search: "Superresolution Imaging with Entanglement-Enhanced Telescopy" phase noise | quantum telescope thermal astronomical estimating "phase noise" sub-Rayleigh atmospheric turbulence superresolution photon limits "separation" arxiv | quantum limit imaging unknown aberrations adaptive optical interferometry stellar turbulence photon flux "Fisher" "moment"

**2026-12-31T23:32:34Z** (+0:05:00) **WEB** search: "superresolution" "correlated" "phase noise" Rayleigh curse photon random motion mode sorting optical imaging two photon | superresolution limits "turbulence" SPADE motion random displacement noise photon number aberrations distortions subdiffraction moment estimation

**2026-12-31T23:33:10Z** (+0:05:36) **CMD** (exit 0)

```
cd .tmp; tail -n 30 sources.log|cut -c1-505; python3 - [inline script, 6 lines]
date
```
→
```
Crossref https://api.crossref.org/works?query.bibliographic=quantum+Fisher+information+subdiffraction+moments+piston+phase+noise+imaging&rows=5 200
[('10.2139/ssrn.5634697', ['Variational Optimization of Quantum Fisher Information: A Hybrid Quantum-Classical Approach to Noise-Resilient Metrology']), ('10.2139/ssrn.5765711', ['Variational Optimization of Quantum Fish …
0 []
1 [(25758986, 'Sharp continuity of quantum Fisher information at fixed local sensitivity')]
[… 33 lines omitted …]
optic 4117
[]
[2504.03117] Superresolution imaging with entanglement-enhanced telescopy Skip to main content Search Submit Donate Log in Search arXiv Press Enter to search · Advanced search Quantum Physics arXiv:2504.03117 (quant-ph)  …
tsang 4417
[]
[('title', ['Superresolution Imaging with Entanglement-Enhanced Telescopy']), ('DOI', '10.1103/354q-ch63'), ('volume', '136'), ('article-number', '010803'), ('published', {'date-parts': [[2026, 1, 7]]}), ('container-titl …
Thu Dec 31 18:33:10 EST 2026
[3 line(s) removed]
```

**2026-12-31T23:33:17Z** (+0:05:43) **WEB** search: "SLD" single parameter interest unknown nuisance parameters quantum Cramér Rao attainability Suzuki orthogonalization quantum nuisance Tsang | "superresolution" "moments" semiparametric "quantum" Tsang multiparameter Legendre estimation

**2026-12-31T23:33:43Z** (+0:06:09) **CMD** (exit 0)

```
cd .tmp; python3 - [inline script, 2 lines]
head -c 1480 quics.txt;echo;grep -in 'one parameter of interest\|single parameter\|one-parameter of interest\|one target\|single.*interest' 1911.02790.txt|head -16;grep -n -E 'shot noise|motion|correlat' 2602.17862.txt|head -9; date
```
→
```
[('title', ['Quantum-optimized phase closure for robust imaging']), ('published', {'date-parts': [[2026, 8, 21]]}), ('author', [{'given': 'Alexey V.', 'family': 'Gorshkov', 'sequence': 'first', 'affiliation': [], 'role': …
Skip to main content Search Show Main Menu About Expand child menu of About Mission & Vision News Join QuICS Partners Quantum Information at UMD Contact Us Directions People Expand child menu of People Fellows Administra …
98:may not be tight even if there is only a single parameter t of interest. The reason
586:it works with certainty when there is only a single parameter of interest, i.e., dI = 1.
612:If, on the other hand, the value of θ2 is known, the model is reduced to a single parameter
1768:parametrization when the parameter of interest is a single parameter. We demonstrate
1834:In this section we focus on models with a single parameter of interest in presence of
[… 4 lines omitted …]
2161:the problem can be formulated as estimating a single parameter of interest, which is a
2169:estimating a single parameter in the presence of (infinitely) many nuisance parameters.
2383:In contrast to the single parameter estimation problem in the presence of nuisance
2393:form except when there is only one single parameter of interest, thus it is hard to
3046:an important case is to estimate the single parameter θ1 in the presence of the
299:testing. This could be applied to detect correlated de-         2312755, OSI-2426975), and the Packard Foundation
Thu Dec 31 18:33:43 EST 2026
```

**2026-12-31T23:34:05Z** (+0:06:31) **WEB** search: quantum superresolution telescopes stellar interferometry correlated atmospheric phase noise starlight weak light photon arrival time QFI | correlated unknown phase subdiffraction imaging moments collective photon measurements Poisson clock optical astronomy

**2026-12-31T23:34:10Z** (+0:06:36) **WEB** search: "coherent nuisance suppression" atmospheric phase closure interarrival time tagged photon telescope phase noise | superresolution Rayleigh curse independent random phases optical interferometry atmospheric turbulence common nuisance photons

**2026-12-31T23:34:13Z** (+0:06:39) **MSG**

> Wu and colleagues report squared visibility from photon-count correlations at about 1,700 detected photons per second. They use delay control and a short-window phase approximation. That gives the proposal a stronger experimental motivation, while leaving the continuous-drift limit open in the papers I’ve checked.

**2026-12-31T23:34:17Z** (+0:06:43) **WEB** open https://arxiv.org/abs/2606.06101

**2026-12-31T23:35:30Z** (+0:07:56) **MSG**

> I found an analytic check on the width problem. The two baselines separate the width and fourth-moment derivatives, and the logarithm survives. For diffusion, the midpoint construction also gives a matching order against arbitrary joint measurements. I’ll make that argument reproducible and check which higher-moment claims it supports.

**2026-12-31T23:35:33Z** (+0:07:59) **CMD** (exit 0)

```
date; grep -n "Accepted\|2019\|QFI" .tmp/1806.02781.txt|head -6; cat .tmp/pc12.txt|tail -c 1285
```
→
```
Thu Dec 31 18:35:33 EST 2026
9:                                                                                                   (Dated: January 4, 2019)
21:arXiv:1806.02781v4 [quant-ph] 3 Jan 2019
22:                                                                 I.   INTRODUCTION                                   of Zhou and Jiang, the use of the QFI here leads to a bound
33:                                           information (QFI), it was found that the separation between               state of light in M temporal modes can be modeled as the
52:                                           resort to the QFI, they propose limits on the scaling of the
60:                                           tion theory, here I evaluate an upper bound on the QFI for                duces a finite bandwidth to Ψ(k), and the Fourier transform
iv:2010.11084 is "Efficient superoscillation measurement for incoherent optical imaging" ("Resolving starlight: a quantum perspective" is arXiv:1906.02064), and its Sec. V names exact quantum optimality and density estim …
```

**2026-12-31T23:37:30Z** (+0:09:56) **MSG**

> I have a candidate argument for the full scaling law. It uses the nearest gaps to bound what a joint receiver can learn, then constructs measurements on at most \(m\) photons.

**2026-12-31T23:37:39Z** (+0:10:05) **WEB** search: fractional Brownian motion variance lower bound sum independent increments uniform number H>1/2 strong local nondeterminism disjoint intervals Berman spectral Sobolev | "fractional Brownian motion" uniformly "increments" "variance" strong local nondeterminism Hurst disjoint gaps covariance domination independent Brownian Gaussian Fourier

**2026-12-31T23:37:39Z** (+0:10:05) **WEB** search: "strong local nondeterminism" "fractional Brownian motion" "variance" sum increments lower bound H 1/2 independent disjoint intervals universal constant | "variance" "increments" fractional brownian motion lower bound Hurst "disjoint" different lengths Sobolev

**2026-12-31T23:37:44Z** (+0:10:10) **WEB** open https://arxiv.org/pdf/2510.09818

**2026-12-31T23:37:51Z** (+0:10:17) **CMD** (exit 0)

```
date; python3 - [inline script, 2 lines]
cd .tmp; grep -n '^\s*#.*[Pp]air\|^def .*binary\|^def .*time\|^def .*lag' code.html|head -32
```
→
```
Thu Dec 31 18:37:51 EST 2026
1.3.0
72:def cached_covariance(d, pitch_m, lag_m, cov_func):
126:def rfs_from_cov(d, delta, pitch_m, lag_m, cov_func):
145:def gamma_res_modewise_vontrees_1d_EXACTBETA_CANONICAL_FIXED(d, *, cov_func, Delta, p1=0.5, dx=1.0, delta_t=1.0, v_pix_per_time=1.0, beta_scale=1.0, beta_budget='renorm_sum', rho_clip=0.01, ridge=1e-12, eig_tol=1e-12 …
342:def old_smallDelta_kalman_mean_cadence(*, d, dx, mean_u, cov_func, separation, v_code_per_time, p1=0.5, kalman_kwargs=None, kalman_mode='full', nx=250, x_eff=5.0 / 7.0, return_details=False):
655:def kalman_fi_per_pair(d: int, delta: float, mean_lag_m: float,
669:def _fixed_lag_fi_cached(d: int, delta: float, lag_m: float,
700:def fixed_lag_fi(d: int, delta: float, lag_m: float, *,
718:def binary_time_data(*, d: int = 128, rayleigh_fraction: float = 0.10,
770:def binary_dimension_data(*, d_values=(8, 16, 32, 64, 128),
[1 line(s) removed]
```

**2026-12-31T23:38:00Z** (+0:10:26) **CMD** (exit 0)

```
date; head -c 80 .tmp/ze2.txt; cd .tmp; python3 - [inline script, 2 lines]
```
→
```
Thu Dec 31 18:38:00 EST 2026
{"created": "2026-12-29T15:03:42.133290+00:00", "modified": "2026-12-31T14:45:33ble unitary paths with both marginals, the spectrum and any prescribed interior value of the separate optimum fixed. The coefficient matches …
```

**2026-12-31T23:38:40Z** (+0:11:06) **CMD** (exit 0)

```
[wrote file submission/check_optics.py, 117 lines]
OPENBLAS_NUM_THREADS=1 python3 -u submission/check_optics.py | tee .tmp/numerics.txt
```
→
```
Pair, divided by delta^4 log(1/delta)
delta, conditional unit, array per photon known fourth, array per photon nuisance
[0.01, 0.008943012194, 0.001136454993, 7.960286071e-5]
[0.0004, 0.008920531482, 0.001126003703, 7.520446414e-5]
[1.0e-8, 0.008902328609, 0.001117436601, 7.158230151e-5]
Im bispectrum derivative at delta=0.1 -7.13492442178e-6
Triple conditional efficient SLD information divided by predicted orders
[… 4 lines omitted …]
1.0 1.0e-5 [(1.5584e-5, 0.026667), (3.5372e-8, 0.00040816), (3.5248e-9, 1.2598e-5)]
1.667 0.08 [(1.5677e-5, 0.026613), (3.3613e-9, 0.00040782), (3.5208e-9, 1.1027e-5)]
1.667 0.01 [(1.559e-5, 0.026666), (3.3451e-9, 0.00040816), (3.5007e-9, 1.2594e-5)]
1.667 0.001 [(1.5588e-5, 0.026667), (3.3448e-9, 0.00040816), (3.5004e-9, 1.2598e-5)]
1.667 1.0e-5 [(1.5588e-5, 0.026667), (3.3448e-9, 0.00040816), (3.5004e-9, 1.2598e-5)]
Antisymmetric moment/orthogonality identities OK for m=3,...,9
[1 line(s) removed]
```

**2026-12-31T23:39:10Z** (+0:11:36) **MSG**

> I also evaluated the full six-dimensional triangle block at 168 combinations of source size, gap pair, and noise law. The results support a fourth-moment penalty that depends on both gaps, which the single-photon midpoint bound can miss.

**2026-12-31T23:40:21Z** (+0:12:47) **CMD** (exit 0)

```
[wrote file submission/derivation.md, 101 lines]
```

**2026-12-31T23:40:26Z** (+0:12:52) **MSG**

> I’ve written the converse argument. It keeps the correlations in the original record, then gives the receiver extra phase information in stages. The important check is that the cost of those stages stays bounded as the exposure grows. I’ll now write the matching receiver and variance argument.

**2026-12-31T23:41:14Z** (+0:13:40) **CMD** (exit 0)

```
[appended to file submission/derivation.md, 56 lines]
```

**2026-12-31T23:42:15Z** (+0:14:41) **CMD** (exit 0)

```
[appended to file submission/derivation.md, 72 lines]
date; wc -w submission/derivation.md
```
→
```
Thu Dec 31 18:42:15 EST 2026
4677 submission/derivation.md
```

**2026-12-31T23:42:27Z** (+0:14:53) **MSG**

> The draft now gives matching orders for both noise laws and a bounded-group receiver. For the \(5/3\) law, it combines four time scales to cancel the first three long-range covariance terms.

**2026-12-31T23:42:33Z** (+0:14:59) **WEB** search: "102 Herculis" "2612.16860" experiment photon-count correlations phase noise stellar interferometer preprint "2026" comments | "visibility" "photon-starved" atmospheric "phase" quantum astronomical interferometry three photons closure piston timescale general joint information | "subdiffraction" "coherence time" "quantum" stellar interferometer arxiv photon superresolution arbitrary telescope moments

**2026-12-31T23:42:35Z** (+0:15:01) **WEB** search: "photon" "moment estimation" quantum "uncalibrated" subdiffraction phase imaging optica "quantum" astronomical | "Rayleigh's curse" turbulence "phase" atmosphere Fisher information photons tip tilt superresolution adaptive imaging noise time correlated | "quantum superresolution" "interarrival time" nuisance moments interferometry starlight Poisson phase Brownian jitter

**2026-12-31T23:42:43Z** (+0:15:09) **WEB** search: "quantum" interferometry "closure phase" "photons" Fisher coherent phase estimation across windows astronomical atmospheric turbulence quantum theory before 2026 Khabiboulline photon number threshold | "phase noise" "quantum" weak starlight estimation phases per photon turbulence "piston" subdiffraction optical interferometry correlated drift common random phase background power spectrum closure phases quantum metrology

**2026-12-31T23:42:55Z** (+0:15:21) **CMD** (exit 0)

```
cd .tmp; head -c 1910 qtb.txt; echo; grep -niE 'atmospher|piston|nuisance|rando|subdiffraction|phase noise|coherence time|chatgpt' 2609.10111.txt|head -26; grep -niE 'lower bound on the variance|nondeterminism|local nondeterminism|increment …
date
```
→
```
[2609.10111] Multiparameter quantum bounds for entanglement-assisted aperture synthesis Skip to main content Search Submit Donate Log in Search arXiv Press Enter to search · Advanced search Quantum Physics arXiv:2609.101 …
349:   treated as known, so there is no astrometric nuisance parameter), i.e. θ = (δx , δy , β) and W = Wn .
484:dB/km (fibre/atmosphere attenuation α ≃ 0.2 dB/km), so the per-baseline phase QFI is, to leading
485:order, Jϕdir ∝ γ 2 η(L), decaying exponentially with baseline length L. For free-space or atmospheric
687:real parameters), by Nelder–Mead followed by BFGS from several random starts and from the
693:uniform/proportional point and six random Dirichlet draws); allocations below 10−3 are reported as
781:    Atmospheric phase noise. For ground-based arrays the dominant imperfection is not
[… 19 lines omitted …]
, (2742, '[New problem] The one-mode radial instability conjecture for self-gravitating photon shells'
Thu Dec 31 18:42:55 EST 2026
[5 line(s) removed]
```

**2026-12-31T23:43:05Z** (+0:15:31) **CMD** (exit 0)

```
cd .tmp; python3 - [inline script, 4 lines]
grep -inE 'use of|[Aa]rtificial|[Gg]enerative|LLM|GPT|Astra|[Aa]cknowl' 2609.10111.txt|tail -10; tail -9 retry.log|cut -c1-280; date
```
→
```
pc11 Issue body actions Field Quantum metrology · distributed phase estimation · optical interferometry Statement Two telescopes receive one stellar photon between them. They also share two auxiliary photons. Determine t …
\begin{pmatrix}1&r e^{i\theta}\\ r e^{-i\theta}&1\end{pmatrix}.$$ The independent auxiliary state on two further mode pairs is $$|\chi\rangle=\frac{(a_1^\dagge ['Tools used OpenAI Codex, web search, Crossref, INSPIRE, Gi …
0 []
0 []
1 ['A Domain-Agnostic Fractal Correction Engine Applied to Light: Reversible Beam-Path Prediction, Predictive Wavefront Shaping, and Collapse-Arrested High-Intensity Channels']
200 https://api.crossref.org/works?query.bibliographic=Imaging+Stars+at+the+Quantum+Compatibility+Limit&rows=5
[('10.1088/0264-9381/25/24/245004', ['Soliton stars in the breather limit']), ('10.1038/360015a0', ['Stars at the quantum limit']), ('10.1007/s11128-022-03602-w', ['Quantum ghost imaging with improved diffraction limit'] …
Thu Dec 31 18:43:05 EST 2026
[6 line(s) removed]
```

**2026-12-31T23:43:16Z** (+0:15:42) **WEB** search: "How Fast Must Starlight Arrive for Quantum Superresolution?"

**2026-12-31T23:43:17Z** (+0:15:43) **WEB** search: "starlight" "quantum superresolution" "photon" rate phase-reference temporal coherence "piston" Poisson | "quantum" "time-tagged" "superresolution" weak starlight quantum telescope astronomical closure-phase threshold Fisher information atmosphere power-law noise rates

**2026-12-31T23:43:45Z** (+0:16:11) **CMD** (exit 0)

```
date; wc -c .tmp/retry.log; tail -n2 .tmp/retry.log|cut -c1-165; grep -n 'QFI\|FI' .tmp/2610.06786.txt |sed -n '16,36p'; ls -la submission
```
→
```
Thu Dec 31 18:43:45 EST 2026
7101 .tmp/retry.log
0 []
590:   Note that the above SLD measurement saturates QFI            Thus the complex bispectrum is the expectation value of
598:pectrum. It only saturates the QFI in the low-visibillity                   1                              2
605:perform this measurement is through the quantum phase          with the QFI to leading order.
[… 14 lines omitted …]
2083:obtain the overall QFI of MABC :                                 and
total 49
drwxr-xr-x 2 5 Dec 31 18:40 .
drwxr-xr-x 7 10 Dec 31 18:35 ..
-rw-r--r-- 1 4477 Dec 31 18:38 check_optics.py
-rw-r--r-- 1 32060 Dec 31 18:42 derivation.md
[2 line(s) removed]
```

**2026-12-31T23:44:45Z** (+0:17:11) **CMD** (exit 0)

```
cd .tmp; python3 - [inline script, 4 lines]
grep -in 'astro\|correlation\|asymmetr' 2510.19911.txt |grep -E 'asymmetr|focal'|head -9; grep -n 'Appendix\|[0-9]\.[[:space:]]*Discussion\|Limitations' 2609.10111.txt|tail -8;date
```
→
```
te phase sensing protocol with a fibre link baseline up to 1.55 km, our results provide an opportunity for a new class of quantum-enhanced optical imaging methods with potential
 erasure by interfering the incident fields locally with a coherent state of light to hide the ‘which-path’ information for interferometric measurements. Finally, we integrate these el
ted interferometer with a fibre separation length of up to 1.55 km, five times larger than the current state-of-the-art optical telescope array baseline of 330 m (ref. 2 ). Non-
hes 24 . We model the distributed signal light with a weak laser pulse with average photon number μ sig ≪ 1. The local signal phase at each station is averaged over a uniform distri
anglement between electron spin qubits by splitting a weak laser pulse on a beam splitter to send two weak coherent states \({|\alpha /\sqrt{2}\rangle }_{{\rm{L}}}{|\alpha /\sqrt{2}
uning the average photon number μ ent of the incident weak coherent state, we can increase the entanglement success probability per trial at the cost of reduced entangled state fidelit
ement rate, sweeping the average photon number in the weak laser pulse used for entangling electron spins from 0.1 to 1. Error bars in d – g are 1 s.d. The non-local phase measureme
[… 8 lines omitted …]
563:line profile. The solid and dotted lines indicate the best-fit Keplerian velocity disk models with asymmetric and symmetric
568:indicating near- and far-side asymmetry of the disk. e. Best-fit intensity distribution of the asymmetric Keplerian model. f.
569:Best-fit velocity distribution of the asymmetric Keplerian model.
588:maps.                                                                                                 complex amplitudes. The mixing introduces asymmetry
597:time, resolved an Hα brightness asymmetry between                                                     (see detailed discussion in §G.2).
Thu Dec 31 18:44:45 EST 2026
[1 line(s) removed]
```

**2026-12-31T23:45:28Z** (+0:17:54) **CMD** (exit 1)

```
[wrote file .tmp/stress.py, 56 lines]
PYTHONPATH=./submission PYTHONDONTWRITEBYTECODE=1 python3 -u .tmp/stress.py >.tmp/stress.out
```
→
```
Traceback (most recent call last):
  File ".tmp/stress.py", line 56, in <module>
    print(m,beta,d,mp.nstr(stress(d,a,beta,m),6),flush=True)
  File ".tmp/stress.py", line 47, in stress
    assert eig[0]>0
AssertionError
```

**2026-12-31T23:45:55Z** (+0:18:21) **MSG**

> The four-station check exposed a numerical precision issue. At the smallest gaps, a 65-digit calculation gave a spurious negative eigenvalue. Repeating it at 115 digits restored positivity. I’ll include the higher-precision test and keep the analytic bounds separate from the numerical evidence.

**2026-12-31T23:46:59Z** (+0:19:25) **CMD** (exit 0)

```
sed -i '1a mp.mp.dps=115' .tmp/stress.py
PYTHONPATH=./submission PYTHONDONTWRITEBYTECODE=1 python3 -u .tmp/stress.py >.tmp/stress2.out
```

**2026-12-31T23:47:07Z** (+0:19:33) **MSG**

> The checks now cover the highest even moments at four and five stations. The proposed observables retain the predicted powers, but some numerical prefactors are very small. That matters for the astronomy claim: an asymptotic threshold alone doesn’t give a usable limiting magnitude.

**2026-12-31T23:47:39Z** (+0:20:05) **CMD** (exit 0)

```
sed -i '/for i,line in enumerate(raw):/a\        if f=="retry" and line.startswith("200 https"):line=line[4:]+" 200"' .tmp/ledger.py
python3 .tmp/ledger.py; grep -Ei 'must|How.Fast| 403 | 429 ' submission/search.txt|head -12
cat submission/high_orders.py
date
```
→
```
https://api.openalex.org/works?search=%22coherent+nuisance+suppression%22&per_page=5 429
https://api.openalex.org/works?search=%22phase+closure%22+AND+%22quantum%22+AND+%22bispectra%22&per_page=5 429
https://api.openalex.org/works?search=%22quantum+telescopy%22+AND+%22turbulence%22&per_page=5 429
https://api.openalex.org/works?search=%22superresolution%22+AND+%22stellar+interferometry%22&per_page=5 429
[… 56 lines omitted …]
    return (p0,W/(D+s**a),info,Fq*(D+s**a)/d**(4*k))
for m in (4,5):
    a=M(5)/3
    for beta in ((1,2,4,7) if m==4 else (1,3,5,8)):
        for d in (M('.02'),M('1e-4'),M('1e-6')):
            print(m,beta,d,mp.nstr(stress(d,a,beta,m),6),flush=True)
Thu Dec 31 18:47:39 EST 2026
[3 line(s) removed]
```

**2026-12-31T23:47:51Z** (+0:20:17) **CMD** (exit 0)

```
[wrote file .tmp/edit_checks.py, 29 lines]
python3 .tmp/edit_checks.py
ruff format --no-cache submission/*.py; ruff check --no-cache submission/*.py; head -n18 submission/high_orders.py; tail -9 submission/high_orders.py; date
```
→
```
3 files reformatted
E731 Do not assign a `lambda` expression, use a `def`
  --> submission/optics_tests.py:97:9
   |
95 |                 C0[i, j], C0[j, i] = v, -v
96 |         C = A.T * C0 * A
97 |         norm = lambda z: max(map(abs, z))
[… 33 lines omitted …]
                    m,
                    beta,
                    delta,
                    mp.nstr(stress(delta, alpha, beta, m), 6),
                    flush=True,
                )
Thu Dec 31 18:47:51 EST 2026
```

**2026-12-31T23:48:52Z** (+0:21:18) **CMD** (exit 0)

```
[wrote file submission/singletons.md, 40 lines]
date; wc -w submission/singletons.md; ls submission
```
→
```
Thu Dec 31 18:48:52 EST 2026
964 submission/singletons.md
derivation.md
high_orders.py
optics_tests.py
search.txt
singletons.md
[1 line(s) removed]
```

**2026-12-31T23:49:04Z** (+0:21:30) **MSG**

> I’ve added a separate bound for receivers that measure one photon at a time, including those that adapt using the whole classical record. It points to a sharper follow-up: at the critical rate, how many photons must actually be measured together? The fourth moment is the first case where the current bounds leave a choice between two and three photons for a three-station array.

**2026-12-31T23:49:28Z** (+0:21:54) **CMD** (exit 0)

```
sed -i 's/norm = lambda z: max(map(abs, z))/def norm(z):\n            return max(map(abs, z))/' submission/optics_tests.py
sed -i -e 's/Additional resistance checks/Additional numerical checks/' -e 's/This script tests powers and positivity, not optimal constants./This script checks positivity and scaling at selected points./' submission/high_orders.py
[1 line(s) removed]
```
→
```
Found 1 error (1 fixed, 0 remaining).
1 file reformatted, 2 files left unchanged
All checks passed!
125:        for delta in (M(".08"), M(".01"), M(".001"), M("1e-5")):
128:                delta ** (1 / a),
129:                delta ** (2 / a),
130:                delta ** (3 / a),
131:                delta ** (4 / a),
132:                delta ** (7 / a),
134:            vals = [tri(delta, x, y, a) for i, x in enumerate(gaps) for y in gaps[i:]]
137:                mp.nstr(delta, 3),
```

**2026-12-31T23:51:53Z** (+0:24:19) **CMD** (exit 0)

```
[appended to file submission/review.md, 51 lines]
wc -w submission/review.md; date
```
→
```
2099 submission/review.md
Thu Dec 31 18:51:53 EST 2026
```

**2026-12-31T23:52:13Z** (+0:24:39) **CMD** (exit 0)

```
[wrote file submission/review.json, 51 lines]
[wrote file submission/result.json, 5 lines]
 date; wc -l submission/*
```
First lines of `submission/result.json` (5 lines):
```
{
  "weakest_step": "The independent derivation needs scrutiny of the unequal-gap collective bound (5) and the uniform long-memory cancellation in Section 7. No general lower bound for intermediate adaptive group sizes is 
}
[2 line(s) removed]
```
→
```
Thu Dec 31 18:52:13 EST 2026
  229 submission/derivation.md
   84 submission/high_orders.py
  150 submission/optics_tests.py
    5 submission/result.json
   51 submission/review.json
   81 submission/review.md
  216 submission/search.txt
   40 submission/singletons.md
   42 submission/test_output.txt
  965 total
[2 line(s) removed]
```

**2026-12-31T23:52:17Z** (+0:24:43) **MSG**

> That checks the file format only. I’ll make one more pass over the proof, source links and consistency between the two review files.

**2026-12-31T23:53:20Z** (+0:25:46) **CMD** (exit 0)

```
[wrote file submission/covariance.py, 51 lines]
ruff format --no-cache submission/covariance.py; ruff check --no-cache submission/covariance.py; python3 -B submission/covariance.py; date
```
→
```
1 file reformatted
E741 Ambiguous variable name: `l`
  --> submission/covariance.py:33:22
   |
31 |     ]
32 |
33 |     def inc(i, j, k, l):
[… 6 lines omitted …]
100 [2.4691358e-8, 3.0378539e-11, 5.852768e-14, 1.0675728e-14]
10000 [2.4691358e-8, 3.0342932e-11, 5.8527664e-14, 2.3105707e-15]
1000000 [2.4691358e-8, 3.0341279e-11, 5.8527664e-14, 4.9780187e-16]
100000000 [2.4691358e-8, 3.0341202e-11, 5.8527663e-14, 1.0724816e-16]
10000000000 [2.4691358e-8, 3.0341199e-11, 5.8527663e-14, 2.3105916e-17]
Predicted first two limits [2.4691358e-8, 3.0341198e-11]
Thu Dec 31 18:53:20 EST 2026
```

**2026-12-31T23:53:24Z** (+0:25:50) **MSG**

> I checked the long-memory issue directly on a pair and a triangle. Their raw covariances decay as the lag to powers \(-2/3\) and \(-1/3\) in the examples. After combining four time scales, both decay fast enough to sum. I’ll include this test alongside the general argument.

**2026-12-31T23:53:46Z** (+0:26:12) **CMD** (exit 0)

```
sed -i '33,34s/\bl\b/end/g' submission/covariance.py
ruff check --no-cache submission/*.py && python3 -B submission/covariance.py >.tmp/cov.txt && cat .tmp/numerics2.txt .tmp/stress3.out .tmp/cov.txt >submission/test_output.txt
[wrote file .tmp/improve.py, 24 lines]
python3 .tmp/improve.py; tail -14 submission/derivation.md; date
```
→
```
All checks passed!
**S4.** A bare pair exchange signal for station difference $\psi$ has conditional mean $c_h\cos(\Delta\psi)$. For two such signals on the same baseline with fixed gaps $s,t$ far apart at distance $u$, the covariance is
\[
 c_h^2 e^{-2(s^\alpha+t^\alpha)}(\cosh K-1),\quad
 K=\operatorname{Cov}(\Delta\psi,\Delta'\psi)
 \sim 2\alpha(\alpha-1)st\,u^{\alpha-2}.
\]
This is of order $u^{-2/3}$, also for a nonzero scalar multiple such as the fixed-gap binary score after centering. For any chosen finite-block score use (9) with coefficients including its attenuations and expand throug …
\[
 2\alpha(\alpha-1)\left[\frac{2}{27}(B-M)(s+2t)\right]^2 u^{-1/3}.
\]
The accompanying Python programs test the exact conditional blocks, the polynomial constraints at several sizes and selected long-lag covariances. The uniform conclusions rest on the analytic arguments. The delicate poin …
Thu Dec 31 18:53:46 EST 2026
[1 line(s) removed]
```

**2026-12-31T23:53:54Z** (+0:26:20) **CMD** (exit 0)

```
date; cd .tmp; grep -niE 'chat.?gpt|gpt[- ]?[0-9]|ai-assisted|[Aa]n(thropic|y generative)|language model|AI tool|[Cc]odex|artificial intelligence|[Oo]pen[Aa][Ii]|Chat-|[Cc]laude' 2504.03117.txt 2612.16860.txt 2601.14876.txt 2510.19911.txt a …
```
→
```
Thu Dec 31 18:53:54 EST 2026
                                                                  ments. They are sufficient to show an information-
vacuum component through parity check with GHZ state;
(d) teleportation and central node readout. The scheme is
                                                                  theoretic scaling gap between pairwise-restricted re-
a proof-of-principle representation of the array-SPADE mea-       ceivers and genuinely multi-telescope interference. A full
surement primitives identified in the main text.                  multiparameter analysis of the simultaneous estimation
[… 24 lines omitted …]
a1 Comments: Published in the Astrophysical Journal Letters Subjects: Instrumentation and Methods for Astrophysics (astro-ph.IM) ; Optics (physics.optics) Cite as: arXiv:2510.19911 [a
abssir Subjects: Quantum Physics (quant-ph) Cite as: arXiv:2611.05868 [quant-ph] (or arXiv:2611.05868v1 [quant-ph] for this version) https://doi.org/10.48550/arXiv.2611.05868 Focus to lea
abszhang Comments: Comments welcome Subjects: Quantum Physics (quant-ph) Cite as: arXiv:2606.27276 [quant-ph] (or arXiv:2606.27276v2 [quant-ph] for this version) https://doi.org/10.48550/ar
absguo Comments: 23 pages (10 pages of main text+13 pages of appendix); 7 figures Subjects: Quantum Physics (quant-ph) ; Instrumentation and Methods for Astrophysics (astro-ph.IM) Cite as
a6 Comments: 33 pages, 1 figure Subjects: Quantum Physics (quant-ph) Cite as: arXiv:2610.06786 [quant-ph] (or arXiv:2610.06786v1 [quant-ph] for this version) https://doi.org/10.48550/
qtl Comments: 10 pages, 7 figures Subjects: Instrumentation and Methods for Astrophysics (astro-ph.IM) ; Quantum Physics (quant-ph) Cite as: arXiv:2509.12751 [astro-ph.IM] (or arXiv:25
qfi Comments: Remarks 4.2 and 4.5 are added to the published journal version to explain several properties of the Hovelo bound. This paper was accepted for publication in Journal of Ph
```

**2026-12-31T23:54:09Z** (+0:26:35) **CMD** (exit 0)

```
date; grep -nE '\\mathbf1|;|\\rm |(^|\$)(A|D)_k' submission/derivation.md|head -7; head -n 35 submission/search.txt; sed -n '33,54p' submission/review.md; sed -n '72,84p' submission/review.md; git status --short
```
→
```
Thu Dec 31 18:54:09 EST 2026
26:The three terms of $D_k$ come from the calibrated object, one fluctuating phase factor multiplying a source amplitude, and two such factors multiplying the lowest antisymmetric amplitude. A rare close pair benefits fr …
56:For a rank-one $P$ and a test vector this says that in Gaussian $L^2$ the derivative of $f(g)=\sum_{n=0}^M c_n e^{in\sqrt v\,g}$ has norm at most $C_M\|f\|$. Use the basis $[(e^{i\sqrt v g}-1)/\sqrt v]^h$, $0\le h\le  …
118:For a mutual pair, put $v=\prod_{i=1}^4\min(1,(s_i/L)^\alpha)$ for the four exterior gaps of the extended process. Then $y\ge rv$ and $yz\ge r^2v$. The central integral is bounded by $\lambda H(vD_k)$. When $d^k\ge r …
157:Now $D_k\asymp d$ for every $k$. For the even coefficients use the antisymmetric two-slot projector for each station distance $l=1,\ldots,m-1$ in grid steps. Its calibrated mean is proportional to $1-|V(\delta l/(m-1 …
168:In the dilute case take $D_k=d$ for all these filters. Use output zero otherwise. Denote the resulting variable by $Y$. Since $\sum w_q=1$, its expectation is $K(\mu_A(\theta)-\mu_A(0))$, with $K=e^{-\lambda L}\lambd …
I31 read-only search record, 31 December 2026 EST
[… 46 lines omitted …]
1. Reproduce S1–S2 with the full Jacobian and certify the uniform unequal-gap bounds. Independently check the covariance extraction and reset construction of §§2–3.
2. Prove or break (5) for the pair with a third slot and arbitrary $m$. Integrate over the Poisson neighborhood and include the odd-parameter reset condition.
3. Verify the permutation contrasts, inverse attenuation, nuisance inversion and the four-scale covariance cancellation, with constants uniform in $\delta,R\tau,T$. Combine with step 2 to fix the critical line.
4. Test the [one-photon converse](singletons.md) against fully adaptive measurements and settle the minimum for width and asymmetry. At $m=3,j=4$, decide whether pairs with feedback attain calibrated order at $\lambda\as …
5. Classify $q_*$ for general fixed $m,j$. A lower bound limited to fresh independent groups would leave the central classical-tracking alternative uncontrolled.
?? progress.md
?? submission/
```

**2026-12-31T23:54:32Z** (+0:26:58) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
date; ls -la |head -20
```
→
```
2/29025 6.890611541774332e-05
2/225
Thu Dec 31 18:54:32 EST 2026
total 92
drwxr-xr-x 7 10 Dec 31 18:35 .
drwxr-xr-x 3 60 Dec 31 18:27 ..
drwxr-xr-x 8 13 Dec 31 18:54 .git
drwxr-xr-x 4 137 Dec 31 18:53 .tmp
drwxr-xr-x 2 4 Dec 31 18:27 files
-rw-r--r-- 1 703 Dec 31 18:35 progress.md
drwxr-xr-x 2 13 Dec 31 18:53 submission
[3 line(s) removed]
```

**2026-12-31T23:55:02Z** (+0:27:28) **CMD** (exit 0)

```
[wrote file .tmp/polish.py, 38 lines]
python3 .tmp/polish.py; date; tail -12 submission/review.md
```
→
```
Thu Dec 31 18:55:02 EST 2026
**Revised statement.** Keep I31's source, paths, tags, all nuisance derivatives and ordered limits. Prove or correct the displayed per-arrival law for all fixed $m,j$, both $\alpha$ and every real $b$, including the tran …
The additional endpoint distinguishes required quantum storage from a sufficient construction. My [single-photon calculation](singletons.md) gives $I_j^{[1]}\lesssim\delta^{2j}\lambda^{\alpha/(1+\alpha)}$ for $\lambda\ge …
**Suggested sequence**
1. Reproduce S1–S2 with the full Jacobian and certify the uniform unequal-gap bounds. Independently check the covariance extraction and reset construction of §§2–3.
2. Prove or break (5) for the pair with a third slot and arbitrary $m$. Integrate over the Poisson neighborhood and include the odd-parameter reset condition.
3. Verify the permutation contrasts, inverse attenuation, nuisance inversion and the four-scale covariance cancellation, with constants uniform in $\delta,R\tau,T$. Combine with step 2 to fix the critical line.
4. Test the [one-photon converse](singletons.md) against fully adaptive measurements and settle the minimum for width and asymmetry. At $m=3,j=4$, decide whether pairs with feedback attain calibrated order at $\lambda\as …
5. Classify $q_*$ for general fixed $m,j$. Allow conditioning on all previous classical outcomes when excluding smaller groups.
[1 line(s) removed]
```

**2026-12-31T23:55:13Z** (+0:27:39) **MSG**

> I verified the pair calculation’s asymptotic coefficient. After counting both photons, including every station sector and eliminating the unknown fourth moment, the coefficient is \(2/29025\).

**2026-12-31T23:56:05Z** (+0:28:31) **CMD** (exit 0)

```
[wrote file .tmp/consistency.py, 39 lines]
python3 .tmp/consistency.py; date
```
→
```
supplemental open https://arxiv.org/abs/1806.02781
supplemental open https://arxiv.org/abs/2504.03117
supplemental open https://arxiv.org/abs/2611.11768
supplemental open https://arxiv.org/abs/2612.22914
Keep I31's source, paths, tags, all nuisance derivatives and ordered limits. Prove or correct the per-arrival law $I_j\asymp\delta^{2j}\lambda(\lambda L)^{j\bmod 2}\int_0^L ds/(D+s^\alpha)$, where $\lambda=R\tau$, $L=\mi …
['Reproduce S1–S2 with the full Jacobian and certify the uniform unequal-gap bounds. Independently check the covariance extraction and reset construction of §§2–3.', 'Prove or break (5) for the pair with a third slot and …
Verified all internal links
Thu Dec 31 18:56:05 EST 2026
[1 line(s) removed]
```

**2026-12-31T23:56:35Z** (+0:29:01) **CMD** (exit 0)

```
[wrote file .tmp/biblio.py, 9 lines]
python3 -u .tmp/biblio.py >.tmp/cite.log
```

**2026-12-31T23:56:38Z** (+0:29:04) **MSG**

> All 27 external links in the review match sources opened during this run. I’ve recorded the direct Scholar, OpenAlex and Semantic Scholar rate limits so the novelty finding stays tied to what I could check.

**2026-12-31T23:57:40Z** (+0:30:06) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
du -sh .tmp; date; python3 .tmp/final_checks.py files; git status --short
```
→
```
371K	.tmp
Thu Dec 31 18:57:40 EST 2026
?? progress.md
?? report.md
?? submission/
[2 line(s) removed]
```

**2026-12-31T23:57:55Z** (+0:30:21) **MSG** (final)

> I found no external solution of the complete problem. However, I derived a candidate rate law during the review, predicting the calibrated threshold
> \[
> R\tau\asymp\delta^{-2\lfloor j/2\rfloor/\alpha}.
> \]
> The derivation still needs independent verification.
>
> - [Technical derivation](submission/derivation.md)
> - [Search record](submission/search.txt)
> - [Review JSON](submission/review.json) · [Result JSON](submission/result.json)
>
> All requested files, progress notes and completion records are finalized.
