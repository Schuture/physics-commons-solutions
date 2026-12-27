# [PC-8303] Tin whisker elongation during aging and cycling with a prescribed cracked root

### Problem

[PC-8303 · Quantitative elongation of tin whiskers during aging and thermal cycling](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8303)

### Which open part does this address?

For an already nucleated whisker, estimate the aging rate and length added per thermal cycle given an effective grain-boundary diffusivity, loading history and root geometry. The model takes the narrowing and cracking history as input. Predicting that history, determining local material parameters and testing the calculated increments against measured striation spacings remain open.

### Earlier submissions this builds on

None.

### Result

A two-dimensional isotropic annulus with a blocked root arc $|\theta|<\phi$ gives numerical conductances for prescribed outer potential and for uniform supply. For example, $G_L(0.5,0.75\pi)=0.501109577726$ for prescribed outer potential. Analytical limits, graded finite elements and [sector-based finite volumes](data/polar_fvm.csv) check the solver. An example of room-temperature aging with intermetallic growth gives 0.0871 nm/s at 1,000 s and 18.93 µm added from 900 s to $10^6$ s for pure Sn at 298 K with $\varepsilon_i^0=-0.002$ and $B_S=1.76\times10^{-19}$ m²/s (Section 4).

The cycling examples start stress-free on Si at −40 °C. Each of 250 cycles consists of a 15 min ramp to +85 °C, a 15 min hold, a 15 min ramp back and a 15 min hold. With $x=(n-1)/249$, prescribe $a_n=a_0(1-0.85x)$ and $\phi_n=0.98\pi x$. The **final radius is $0.15a_0$ (0.30 µm) and the final crack half-angle is $0.98\pi$**. The Laplace model uses $a_0=d_f=\ell=2$ µm, $E'_f=78$ GPa, $\Delta\alpha=20.8\times10^{-6}$ K$^{-1}$, a 12 MPa yield cap, $D_{\rm eff}(298\,\mathrm K)=4\times10^{-16}$ m²/s and $Q_{\rm gb}=40$ kJ/mol. The **friction stress is 1 MPa** on the intact arc. The **oxide product $t_{\rm ox}\tau_{\rm ox}=2$ Pa·m** acts around the full perimeter. These are scenario assumptions.

| Outer radius $b$ | First increment | Largest increment | Cycle | Total added in 250 cycles |
|---|---:|---:|---:|---:|
| 100 µm | 75.0 nm | 220.1 nm | 206 | 34.33 µm |
| 12 µm | 42.3 nm | 131.3 nm | 211 | 19.44 µm |

At $b=100$ µm, changing only the final radius to $0.50a_0$ gives 124.4 nm at cycle 214 and 26.14 µm total. Changing only the final half-angle to $0.50\pi$ gives 167.7 nm at cycle 173 and 26.13 µm total. Changing only the timing between the original endpoints gives 29.25 µm (quadratic path, −14.8%) and 38.34 µm (square-root path, +11.7%). Those changes do not bound endpoint sensitivity.

[Sarobol et al., pp. 12–13](https://catalogimages.wiley.com/images/db/pdf/9780470907238.excerpt.pdf#page=12) already describe the rise and fall of growth rate. They introduce Eq. (1.7) after partial detachment. The contribution here is a geometry-dependent conductance and conditional cycle-by-cycle calculation.

### Claim

Partial result. Comparisons with individual whisker length histories are still needed.

### Materials

[Solution and reproduction instructions](solution.md) · [Endpoint comparisons](data/endpoint_sensitivity.csv) · [Fixed-endpoint comparisons](data/path_sensitivity.csv) · [Result](result.json)

### Sources used

- [Boettinger et al. (2005), Acta Materialia 53, 5033–5050](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=853388)
- [Sarobol et al. (2016), Mitigating Tin Whisker Risks, Ch. 1](https://catalogimages.wiley.com/images/db/pdf/9780470907238.excerpt.pdf)
- [Chason et al. (2008), Applied Physics Letters 92, 171901](https://nepp.nasa.gov/whisker/reference/tech_papers/2008-Chason-whisker-Sn-and-SnPb.pdf)
- [Wang, Blendell & Handwerker (2014), Journal of Materials Science 49, 1099–1113](https://doi.org/10.1007/s10853-013-7788-5), prior result listed in the problem
