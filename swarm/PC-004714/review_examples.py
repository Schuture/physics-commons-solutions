#!/usr/bin/env python3
"""Monochromatic full-mode lens test and Wood spacing in the former example.

Units c = L = lambda_c = 1.  The input and output ports are propagating
Fourier orders of the W=D periodic scalar cell at zero Bloch offset.
Nothing in this diagnostic estimates a finite-F bandwidth.
"""
import json
import math
from pathlib import Path

import numpy as np

F = 100.0
NA_LENS = 0.5
W = 2 * F * NA_LENS / math.sqrt(1 - NA_LENS**2)
M = math.floor(W)
ORDERS = np.arange(-M, M+1)
WEIGHT = np.sqrt(1 - (ORDERS / W)**2)  # k_z/k at omega_c
P = 15
CARRIER = 100
SHIFT = 1/3


def packet():
    """E-field coefficients of a normalized trigonometric polynomial."""
    j = ORDERS - CARRIER
    coefs = [math.comb(2*P, P+int(i)) if abs(i) <= P else 0 for i in j]
    return (np.array(coefs) * np.exp(2j*np.pi*SHIFT*j)
            / math.sqrt(math.comb(4*P, 2*P)))


def lens_matrix(n, focal_length):
    """Midpoint Fourier quadrature, with flux normalization on both ports.

    P_RL is unitary on the output orders, so omitting its row phases
    preserves all the norms tested below.
    """
    if n <= 4*M:
        raise ValueError("Need distinct bins for all order differences")
    x = (np.arange(n) + 0.5) / n - 0.5
    lens = (np.ones_like(x) if math.isinf(focal_length) else
            np.exp(-2j*np.pi * (np.hypot(focal_length, W*x) - focal_length)))
    difference = ORDERS[:, None] - ORDERS[None, :]
    coefficients = np.fft.fft(lens) / n
    origin = np.exp(1j*np.pi * (1 - 1/n) * difference)
    projected = coefficients[difference % n] * origin
    return projected * np.sqrt(WEIGHT[:, None] / WEIGHT[None, :])


def lens_test():
    f = packet()
    a = f * np.sqrt(WEIGHT)
    incident_power = np.linalg.norm(a)**2
    a /= math.sqrt(incident_power)
    e0 = np.eye(len(ORDERS))[M]
    assert np.allclose(np.linalg.norm(f), 1)
    flat = lens_matrix(1024, math.inf)
    flat_err = float(np.max(np.abs(flat-np.eye(len(ORDERS)))))
    assert flat_err < 1e-12
    # A second, spectrally truncated Gaussian for comparison only.
    g = (np.exp(-(np.pi*7*(ORDERS-102)/W)**2 + 2j*np.pi*0.32*ORDERS)
         * np.sqrt(WEIGHT))
    g /= np.linalg.norm(g)
    rows = []
    for n in (1024, 4096, 16384, 65536):
        U = lens_matrix(n, F)
        normal = float(np.linalg.norm(U @ e0))
        localized = float(np.linalg.norm(U @ a))
        rows.append({"midpoints": n, "normal_norm": normal,
                     "packet_norm": localized,
                     "packet_over_normal": localized / normal,
                     "gaussian_norm": float(np.linalg.norm(U @ g))})
    assert abs(rows[-1]["packet_over_normal"] - rows[-2]["packet_over_normal"]) < 1e-8
    # Independent Parseval bound in lens_test.md. No FFT is needed for it.
    C = math.comb(4*P, 2*P) / 2**(4*P)
    moment = 1 / ((4*P-1) * math.pi**2) + (3/4)**(2*P) / (3*C)
    mu = CARRIER + W**2 * SHIFT / math.hypot(F, W*SHIFT)
    spread2 = P**2 / (4*P-1) + (W**2/F)**2 * moment
    power_sum = math.fsum(
        math.sqrt(1 - ((CARRIER+j)/W)**2) * math.comb(2*P, P+j)**2
        for j in range(-P, P+1)) / math.comb(4*P, 2*P)
    assert math.isclose(incident_power, power_sum, rel_tol=2e-15)
    ratio = math.sqrt(spread2 / (power_sum * (1-NA_LENS**2))) / (mu-M)
    need = (math.sqrt(0.60)-0.15) / 1.15
    assert rows[-1]["packet_over_normal"] < ratio < 0.42 < need
    return {"N_p": len(ORDERS), "M": M, "F_infinite_control_max_entry_error": flat_err,
            "packet": {"p": P, "carrier": CARRIER, "shift": SHIFT},
            "quadrature": rows,
            "parseval": {"C": C, "input_flux": power_sum,
                         "second_moment_upper": moment, "mu": mu,
                         "spread_squared_upper": spread2, "ratio_upper": ratio},
            "required_ratio_eta_0.60_eps_0.15": need}


def wood_test():
    # The old number is used only to test the theorem's hypothesis.
    b_test = 0.1097
    x_min, x_max = W*(1-b_test/2), W*(1+b_test/2)
    crossed = list(range(math.ceil(x_min), math.floor(x_max)+1))
    centered = 2 * min(W-math.floor(W), math.ceil(W)-W) / W
    assert crossed == list(range(110, 122))
    assert 0 < centered <= 1/W < b_test
    return {"spacing_over_omega_c": 1/W,
            "centered_width_supremum": centered,
            "tested_width_from_withdrawn_example": b_test,
            "endpoints_in_order_units": [x_min, x_max],
            "threshold_absolute_orders": crossed,
            "distinct_thresholds": len(crossed),
            "new_propagating_orders_per_side": 2*len(crossed)}


def main():
    data = {"geometry": {"F_over_L": F, "NA_lens": NA_LENS, "W_over_L": W,
                         "D_over_L": W, "L_over_lambda_c": 1, "bloch_offset": 0},
            "lens": lens_test(), "wood": wood_test()}
    out = Path(__file__).with_name("review_examples.json")
    encoded = json.dumps(data, indent=2, allow_nan=False)
    out.write_text(encoded + "\n", encoding="utf-8")
    print(encoded)


if __name__ == "__main__":
    main()
