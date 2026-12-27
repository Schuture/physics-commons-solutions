#!/usr/bin/env python3
"""PC-010110. Matched initial light rays on the uniform and Möbius rings.

Reconstruct a local MI graph from both vacua on small rings. Evolve the
same narrowing one-particle packet on larger rings in the physical site
basis. No fit of angle, time, velocity or lapse is made to the packet.
"""

import json
from math import isqrt, log, pi
from pathlib import Path

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

BETA = log(3) / 2
THETA0 = pi / 3
T_END = pi / 3


def ring(L, beta):
    """Site Hamiltonian in lattice time. The boundary bond includes the twist."""
    if L < 4 or L % 2:
        raise ValueError("L must be even, at least four")
    a = 2 * pi / L
    theta = a * np.arange(L)
    v = np.cosh(2 * beta) - np.sinh(2 * beta) * np.cos(theta + a / 2)
    s = (-1) ** (L // 2 - 1)
    edge = -0.5 * v[:-1]
    corner = np.array([-0.5 * s * v[-1]])
    H = diags([corner, edge, edge, corner], [1 - L, -1, 1, L - 1], shape=(L, L), format="csr")
    return theta, H


def entropy(p):
    p = np.clip(p, 1e-15, 1 - 1e-15)
    return -p * np.log(p) - (1 - p) * np.log1p(-p)


def vacuum_graph(L, beta):
    """Use the actual occupied projector, including its computed diagonal."""
    _, H = ring(L, beta)
    ev, U = np.linalg.eigh(H.toarray())
    assert np.sum(ev < 0) == L // 2
    occ = U[:, ev < 0]
    C = occ @ occ.T
    p = np.diag(C)
    mid = (p[:, None] + p[None, :]) / 2
    half_gap = np.hypot((p[:, None] - p[None, :]) / 2, C)
    I = (
        entropy(p[:, None])
        + entropy(p[None, :])
        - entropy(mid - half_gap)
        - entropy(mid + half_gap)
    )
    np.fill_diagonal(I, 0.0)
    # Select the two largest MI partners without using the Hamiltonian graph.
    partners = np.argsort(I, axis=1)[:, -2:]
    j = np.arange(L)[:, None]
    actual = np.sort(partners, axis=1)
    cycle = np.sort((j + np.array([-1, 1])) % L, axis=1)
    assert np.array_equal(actual, cycle)
    order = np.sort(I, axis=1)
    gap = np.min(order[:, -2] - order[:, -3])
    weights = 1 / np.sqrt(I[j, partners])
    lengths = 2 * pi * weights / (weights.sum() / 2)
    return C, I, float(gap), float(np.max(np.abs(lengths / (2 * pi / L) - 1)))


def graph_test(L):
    C0, I0, gap0, dev0 = vacuum_graph(L, 0)
    Cb, Ib, gapb, devb = vacuum_graph(L, BETA)
    row = {
        "L": L,
        "twist": (-1) ** (L // 2 - 1),
        "cycle_verified": True,
        "max_abs_delta_C": float(np.max(np.abs(C0 - Cb))),
        "max_abs_delta_MI_all_pairs": float(np.max(np.abs(I0 - Ib))),
        "min_MI_gap_second_to_third": min(gap0, gapb),
        "max_relative_edge_error": max(dev0, devb),
    }
    assert row["max_relative_edge_error"] < 1e-11
    assert row["max_abs_delta_C"] < 1e-11 and row["max_abs_delta_MI_all_pairs"] < 1e-11
    return row


def initial_packet(theta):
    """Triangular Fourier window at positive half-integer momenta."""
    L = len(theta)
    P = isqrt(L)
    W = int(np.cbrt(L))
    assert P - W >= 0 and P + W < L // 2
    # n=0,...,L/2-1 in the envelope denotes k=pi/2 + a(n+1/2).
    coeff = np.zeros(L, dtype=complex)
    d = np.arange(-W, W + 1)
    coeff[P + d] = (1 - np.abs(d) / (W + 1)) * np.exp(-1j * d * THETA0)
    coeff /= np.linalg.norm(coeff)
    carrier = (1j) ** (np.arange(L) % 4)
    psi = carrier * np.exp(0.5j * theta) * np.fft.ifft(coeff, norm="ortho")
    return psi, P, W


def transported_center(W, beta, time, nodes):
    """Continuum circular mean after transporting the same finite initial density.

    Only the squared Fourier window enters the density. The transformation
    Z -> (Z-r)/(1-rZ) with r=tanh(beta) implements the u coordinate on
    the unit circle. Rotate by time in u and then undo that transformation.
    """
    theta = 2 * pi * np.arange(nodes) / nodes
    y = (theta - THETA0) / (2 * pi)
    kernel = (W + 1) * (np.sinc((W + 1) * y) / np.sinc(y)) ** 2
    density = kernel**2
    r = np.tanh(beta)
    z = np.exp(1j * theta)
    u = (z - r) / (1 - r * z)
    rotated = np.exp(1j * time) * u
    image = (rotated + r) / (1 + r * rotated)
    return float(np.angle(np.dot(density, image)))


def evolve(L, beta):
    theta, H = ring(L, beta)
    psi0, P, W = initial_packet(theta)
    a = 2 * pi / L
    times = np.linspace(0, T_END, 17)
    # Complex exponential action on the full site Hamiltonian.
    generator = (-1j / a) * H
    dpsi = generator @ psi0
    psi = expm_multiply(
        generator, psi0, start=0, stop=T_END, num=len(times), endpoint=True, traceA=0.0
    )
    prob = np.abs(psi) ** 2
    norm_error = np.max(np.abs(prob.sum(axis=1) - 1))
    phase = np.exp(1j * theta)
    z = prob @ phase
    center = np.unwrap(np.angle(z))
    dz = (2 * np.real(psi0.conj() * dpsi)) @ phase
    speed = np.imag(dz / z[0])
    distance = np.angle(np.exp(1j * (theta[None, :] - center[:, None])))
    width = np.sqrt(np.sum(prob * distance**2, axis=1))
    # atan2 keeps the continuous trajectory through theta=pi.
    u0 = 2 * np.arctan(np.exp(2 * beta) * np.tan(THETA0 / 2))
    u = u0 + times
    ray = 2 * np.arctan2(np.exp(-2 * beta) * np.sin(u / 2), np.cos(u / 2))
    cont = transported_center(W, beta, T_END, 8192)
    # Use the branch nearest the calculated point ray.
    cont += 2 * pi * round((ray[-1] - cont) / (2 * pi))
    coarse = transported_center(W, beta, T_END, 4096)
    quadrature_change = abs(np.angle(np.exp(1j * (cont - coarse))))
    assert quadrature_change < 1e-12
    assert norm_error < 1e-9
    assert abs(center[0] - THETA0) < 1e-12
    row = {
        "L": L,
        "P": P,
        "W": W,
        "beta": beta,
        "initial_angular_speed": float(speed),
        "width_initial_rad": float(width[0]),
        "width_final_rad": float(width[-1]),
        "max_width_rad": float(np.max(width)),
        "max_excess_on_one_site": float(prob.max()),
        "max_norm_error": float(norm_error),
        "final_angle_rad": float(center[-1]),
        "ray_at_end_rad": float(ray[-1]),
        "continuum_packet_endpoint_rad": float(cont),
        "continuum_quadrature_change_rad": float(quadrature_change),
        "endpoint_lattice_minus_continuum_packet_rad": float(center[-1] - cont),
        "endpoint_continuum_packet_minus_point_ray_rad": float(cont - ray[-1]),
        "abs_endpoint_error_rad": float(abs(center[-1] - ray[-1])),
        "max_ray_error_rad": float(np.max(np.abs(center - ray))),
        "abs_endpoint_gap_from_product_rad": float(abs(center[-1] - THETA0 - T_END)),
        "times": times.tolist(),
        "centers": center.tolist(),
        "rays": ray.tolist(),
    }
    print(
        f"L={L:5d} beta={beta:.6f} width={width[0]:.5f}->{width[-1]:.5f} "
        f"v0={speed:.6f} theta={center[-1]:.8f} maxerr={row['max_ray_error_rad']:.3e} "
        f"max_prob={prob.max():.3e} norm_err={norm_error:.2e}",
        flush=True,
    )
    return row


def main():
    data = {
        "theta0": THETA0,
        "t_end": T_END,
        "beta_deformed": BETA,
        "analytic_endpoint_difference_rad": pi / 3,
        "graphs": [graph_test(L) for L in (4, 6, 24, 66, 96, 192)],
        "runs": [],
    }
    for L in (384, 768, 1536, 3072, 6144):
        flat = evolve(L, 0.0)
        deformed = evolve(L, BETA)
        data["runs"].append(
            {
                "L": L,
                "flat": flat,
                "deformed": deformed,
                "endpoint_difference_rad": deformed["final_angle_rad"] - flat["final_angle_rad"],
            }
        )
    out = Path(__file__).with_name("matched_data.json")
    out.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
