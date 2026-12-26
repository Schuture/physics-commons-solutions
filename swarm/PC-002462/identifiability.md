# What three mass ratios can determine

This is a statement about the information in three positive amplitude measurements. It puts no restrictions on what additional field equations, other simulations or priors might determine.

At fixed retarded time and extraction order let $y_i>0$ be the measured amplitude divided by $\eta_i$, for distinct $\eta_i>0$. If the **unscaled** amplitude has an expansion $a(\eta)=c_1\eta+c_2\eta^2+\cdots$, the scaled function $f(\eta)=a(\eta)/\eta$ has $f(0)=c_1$ and $f'(0)=c_2$. These are formal amplitude coefficients. Relating one to a specific sourced radiative field would require further assumptions.

Choose any $c>0$ for the intercept. There is a unique cubic or lower-degree polynomial $p$ interpolating $(0,\log c)$ and the three $(\eta_i,\log y_i)$. In particular, the Lagrange formula is well-defined because the four abscissae are distinct. For each real $\lambda$ let

$$
 G(x)=x\prod_{i=1}^3(1-x/\eta_i), \qquad
 f_\lambda(x)=\exp(p(x)+\lambda G(x)).
$$

Every member is positive and analytic on the real axis. Since $G(0)=G(\eta_i)=0$ and $G'(0)=1$, each fits the three measurements exactly and has the same intercept $c$. But

$$
 \frac{1}{4}\frac{f'_\lambda(0)}{f_\lambda(0)}
 = \frac{p'(0)+\lambda}{4}.
$$

Thus an arbitrary prescribed ratio $b$ is obtained with $\lambda=4b-p'(0)$. The fitted line in the analysis is an ansatz that neglects higher terms. Without restrictions on those terms, three samples do not bound this coefficient. These interpolants are a counterexample to an inference from sampled amplitudes alone. They are not proposed as physical waveforms.

## Reproduce the example independently

Run `python3 identifiability.py` with the included samples. It uses the order-2 point amplitudes at $u=400$ from SXS:BBH:3991, 3997 and 3998, sets $c$ to the fitted intercept, and checks examples with $b=0$ and $b=1/2$. It also recomputes the order and pair dependence without importing the comparison code.

For the related issue of interpreting a noisy mode as an upper limit, consider an unconstrained sum $z=s+b$ of a candidate signal and a residual. Given any measured $z$, choosing $s=Kz$ and $b=(1-K)z$ reproduces it for arbitrary real $K$, including $K>1$. Even the RMS of $z$ alone therefore gives no component bound without restrictions on the residual or on interference. Differences between extraction orders or resolutions can also miss a bias shared by all of them. This explains why §5 quotes the measured diagnostics without a coverage claim.
