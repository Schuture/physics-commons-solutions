"""Standardized overshoot temperature trajectories (P, D, T_post) for PC-001172.

Every shape function (except `make_bochow_fn`) shares the same three parameters:
  - P:      peak global mean temperature above pre-industrial [C] (P > max(T_ref, T_post))
  - D:      duration control parameter [yr]:
            * When T_post <= T_ref: exact finite duration spent strictly above T_ref.
            * When T_ref < T_post < P: nominal (extrapolated) base width at T_ref;
              cooling stops continuously at T_post without undershooting to T_ref or
              jumping back up (actual time above T_ref is infinite). For piecewise-linear
              triangles, this preserves the warming duration frac_up*D from T_ref to P,
              the cooling slope (P - T_ref)/((1 - frac_up)*D), the exact finite time
              above T_post = D*(P - T_post)/(P - T_ref), and the exact finite time above
              any threshold T_c in (T_post, P): D*(P - T_c)/(P - T_ref).
  - T_post: post-overshoot stabilization temperature above PI [C] (T_post < P;
            exp_tail additionally requires T_post < T_ref)

A short linear pre-ramp of length `t_approach` connects the initial equilibrium
temperature `T_0` to `T_ref` at `t = t_approach`, and the post-overshoot decline
reaches `T_post` continuously and holds constant thereafter.
"""

from __future__ import annotations

import numpy as np


def make_overshoot_fn(
    shape: str,
    P: float,
    D: float,
    T_post: float,
    T_ref: float,
    T_0: float = 0.5,
    t_approach: float = 50.0,
    t_return_min: float = 50.0,
):
    """Return (T_func(t_yr), t_end_forcing_yr) for the requested trajectory shape."""
    if D <= 0.0:
        return (lambda _t: T_post), t_approach
    if P <= T_ref:
        raise ValueError(f"Peak P={P} must exceed reference T_ref={T_ref}")
    if T_post >= P:
        raise ValueError(f"Post-overshoot T_post={T_post} must be less than peak P={P}")
    t0 = float(t_approach)

    if shape in ("triangle_sym", "asym_fast_up", "asym_slow_up"):
        frac_up = {"triangle_sym": 0.5, "asym_fast_up": 0.2, "asym_slow_up": 0.8}[shape]
        t_up = frac_up * D
        t_down = (1.0 - frac_up) * D
        t_peak = t0 + t_up
        t_cross_down = t0 + D
        if T_post > T_ref:
            # Stop cooling continuously once T(t) reaches T_post (no undershoot to T_ref).
            t_settle = t_peak + t_down * ((P - T_post) / (P - T_ref))

            def fn(t: float) -> float:
                if t < t0:
                    return T_0 + (T_ref - T_0) * (t / t0) if t0 > 0 else T_ref
                if t < t_peak:
                    return T_ref + (P - T_ref) * ((t - t0) / t_up)
                if t < t_settle:
                    return P - (P - T_ref) * ((t - t_peak) / t_down)
                return T_post

            return fn, t_settle

        # T_post <= T_ref: continue downward at same cooling rate until reaching T_post
        rate_down = (P - T_ref) / max(t_down, 1e-9)
        t_ret_dur = max(0.0, (T_ref - T_post) / max(rate_down, 1e-9))
        # Ensure we never jump instantaneously when T_post < T_ref
        if T_post < T_ref:
            t_ret_dur = max(t_ret_dur, min(t_return_min, 0.5 * t_down + 1.0))
        t_settle = t_cross_down + t_ret_dur

        def fn(t: float) -> float:
            if t < t0:
                return T_0 + (T_ref - T_0) * (t / t0) if t0 > 0 else T_ref
            if t < t_peak:
                return T_ref + (P - T_ref) * ((t - t0) / t_up)
            if t < t_cross_down:
                return P - (P - T_ref) * ((t - t_peak) / t_down)
            if t < t_settle:
                return T_ref - (T_ref - T_post) * ((t - t_cross_down) / t_ret_dur)
            return T_post

        return fn, t_settle

    if shape == "plateau":
        t_r = 0.1 * D
        t_p1 = t0 + t_r
        t_p2 = t0 + 0.9 * D
        t_cross_down = t0 + D
        if T_post > T_ref:
            t_settle = t_p2 + t_r * ((P - T_post) / (P - T_ref))

            def fn(t: float) -> float:
                if t < t0:
                    return T_0 + (T_ref - T_0) * (t / t0) if t0 > 0 else T_ref
                if t < t_p1:
                    return T_ref + (P - T_ref) * ((t - t0) / t_r)
                if t < t_p2:
                    return P
                if t < t_settle:
                    return P - (P - T_ref) * ((t - t_p2) / t_r)
                return T_post

            return fn, t_settle

        rate_down = (P - T_ref) / max(t_r, 1e-9)
        t_ret_dur = max(0.0, (T_ref - T_post) / max(rate_down, 1e-9))
        t_settle = t_cross_down + t_ret_dur

        def fn(t: float) -> float:
            if t < t0:
                return T_0 + (T_ref - T_0) * (t / t0) if t0 > 0 else T_ref
            if t < t_p1:
                return T_ref + (P - T_ref) * ((t - t0) / t_r)
            if t < t_p2:
                return P
            if t < t_cross_down:
                return P - (P - T_ref) * ((t - t_p2) / t_r)
            if t < t_settle:
                return T_ref - (T_ref - T_post) * ((t - t_cross_down) / t_ret_dur)
            return T_post

        return fn, t_settle

    if shape == "raised_cosine":
        # Smooth sin^2 bump above T_ref of exact duration D (when T_post <= T_ref)
        t_cross_down = t0 + D
        if T_post > T_ref:
            frac = (T_post - T_ref) / (P - T_ref)
            t_settle = t0 + D * (1.0 - float(np.arcsin(np.sqrt(frac))) / np.pi)

            def fn(t: float) -> float:
                if t < t0:
                    return T_0 + (T_ref - T_0) * (t / t0) if t0 > 0 else T_ref
                if t < t_settle:
                    s = np.sin(np.pi * (t - t0) / D)
                    return T_ref + (P - T_ref) * float(s * s)
                return T_post

            return fn, t_settle

        # Linear return from T_ref to T_post matching moderate slope
        t_ret_dur = max(t_return_min, 0.25 * D) if T_post < T_ref else 0.0
        t_settle = t_cross_down + t_ret_dur

        def fn(t: float) -> float:
            if t < t0:
                return T_0 + (T_ref - T_0) * (t / t0) if t0 > 0 else T_ref
            if t < t_cross_down:
                s = np.sin(np.pi * (t - t0) / D)
                return T_ref + (P - T_ref) * float(s * s)
            if t < t_settle:
                return T_ref - (T_ref - T_post) * ((t - t_cross_down) / t_ret_dur)
            return T_post

        return fn, t_settle

    if shape == "exp_tail":
        # Fast rise (0.15*D), exponential decay toward T_post crossing T_ref at exact t0 + D
        if T_post >= T_ref:
            raise ValueError("exp_tail requires T_post < T_ref")
        t_up = 0.15 * D
        t_peak = t0 + t_up
        ratio = (P - T_post) / (T_ref - T_post)
        tau_d = (0.85 * D) / np.log(ratio)
        # Force effectively settled after 6*tau_d
        t_settle = t_peak + 6.0 * tau_d

        def fn(t: float) -> float:
            if t < t0:
                return T_0 + (T_ref - T_0) * (t / t0) if t0 > 0 else T_ref
            if t < t_peak:
                return T_ref + (P - T_ref) * ((t - t0) / t_up)
            return float(T_post + (P - T_post) * np.exp(-(t - t_peak) / tau_d))

        return fn, t_settle

    raise ValueError(f"Unknown shape: {shape}")


def make_bochow_fn(P: float, dt_conv: float, T_post: float, T_0: float = 0.5, t_rise: float = 100.0):
    """Exact Bochow et al. (2023) forcing: linear rise over 100 yr, linear fall over dt_conv."""
    t_settle = t_rise + dt_conv

    def fn(t: float) -> float:
        if t < t_rise:
            return T_0 + (P - T_0) * (t / t_rise)
        if t < t_settle:
            return P + (T_post - P) * ((t - t_rise) / dt_conv)
        return T_post

    return fn, t_settle


def duration_above(T_func, threshold: float, t_max: float, n_pts: int = 20000) -> float:
    """Numerically verify exact time spent above `threshold` on [0, t_max]."""
    ts = np.linspace(0.0, t_max, n_pts)
    vals = np.array([T_func(float(t)) for t in ts])
    mask = (vals > threshold).astype(float)
    return float(np.trapezoid(mask, ts)) if hasattr(np, "trapezoid") else float(np.trapz(mask, ts))


def degree_years_above(T_func, threshold: float, t_max: float, n_pts: int = 20000) -> float:
    """Numerically integrate excess degree-years int max(0, T(t) - threshold) dt."""
    ts = np.linspace(0.0, t_max, n_pts)
    vals = np.array([max(0.0, T_func(float(t)) - threshold) for t in ts])
    return float(np.trapezoid(vals, ts)) if hasattr(np, "trapezoid") else float(np.trapz(vals, ts))


if __name__ == "__main__":
    print("--- T_post < T_ref (T_post=1.0, T_ref=1.5, P=4.0, D=500) ---")
    for sh in ("triangle_sym", "asym_fast_up", "asym_slow_up", "plateau", "raised_cosine", "exp_tail"):
        fn, t_end = make_overshoot_fn(sh, P=4.0, D=500.0, T_post=1.0, T_ref=1.5, T_0=0.5)
        d_num = duration_above(fn, 1.5, t_end + 100.0, 50000)
        dy_num = degree_years_above(fn, 2.05, t_end + 100.0, 50000)
        print(f"{sh:15s}: D_meas={d_num:6.2f} yr (target 500.00) | area>2.05={dy_num:7.1f} K*yr | t_settle={t_end:7.1f} yr")
    print("--- T_post > T_ref (T_post=1.8, T_ref=1.5, P=2.3, D=1000) ---")
    for sh in ("triangle_sym", "asym_fast_up", "asym_slow_up", "plateau", "raised_cosine"):
        fn, t_end = make_overshoot_fn(sh, P=2.3, D=1000.0, T_post=1.8, T_ref=1.5, T_0=0.5)
        ts = np.linspace(0.0, t_end + 200.0, 50000)
        vals = np.array([fn(float(t)) for t in ts])
        min_after_pk = float(np.min(vals[int(np.argmax(vals)):]))
        d_tc = duration_above(fn, 2.0667, t_end + 200.0, 50000)
        d_tp = duration_above(fn, 1.8, t_end + 200.0, 50000)
        assert min_after_pk >= 1.8 - 1e-12, f"Undershoot below T_post in {sh}"
        print(f"{sh:15s}: min_post_pk={min_after_pk:.4f} | D(>Tc)={d_tc:6.2f} yr | D(>Tpost)={d_tp:6.2f} yr | t_settle={t_end:7.2f} yr")
