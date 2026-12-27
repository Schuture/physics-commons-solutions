# (2D TE and complete in-plane gaps): the TE, TM and complete in-plane gap widths are all of order δ^{4/3} at small contrast, with one dielectric realizing the lower bound for both polarizations

Let W_2^TE(δ), W_2^TM(δ) and W_2^c(δ) be the suprema of the relative widths of a TE gap, a TM gap and a common (complete in-plane) gap over periodic dielectrics in the plane with values in [1,1+δ]. For 0<δ≤1/2: exp(−3·10⁸) δ^{4/3} ≤ W_2^c(δ) ≤ min(W_2^TE(δ), W_2^TM(δ)) and W_2^TE(δ), W_2^TM(δ) ≤ 2^{170} δ^{4/3}. So all three are of order δ^{4/3}, and for each δ one real square-periodic scalar dielectric realizes the lower bound for TE, TM and the complete gap at once. With #9798 this settles the two-dimensional exponent in all three settings.

Scope: The two-dimensional part of the small-contrast gap-width problem, for the TE polarization (operator div(ε⁻¹∇)) and for the complete in-plane gap (both polarizations at once); #9798 settled TM only.

Limits: The lower bound is computer assisted: the nonshared-chord inequality is a large exact integer computation joined to an analytic tail bound; it was rerun with identical output and passes a second implementation, but neither is formally verified. The constants are far from optimal; only the exponent is claimed.

Parts: [proof](proof/NOTES.md)
