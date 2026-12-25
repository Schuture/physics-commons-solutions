"""Standalone exact multi-bounce 2D Fresnel geometric-optics ray tracer for
periodic dielectric/reflective solar-sail unit cells (asymptotic Lambda/lam -> inf limit).
"""
import json
import math
import os
import numpy as np


def fresnel_RT(cos_i, n1, n2):
    cos_i = abs(cos_i)
    sin_t2 = (n1 / n2) ** 2 * max(0.0, 1.0 - cos_i * cos_i)
    if sin_t2 >= 1.0:
        return 1.0, 1.0, 0.0, 0.0, None
    cos_t = math.sqrt(1.0 - sin_t2)
    rs = (n1 * cos_i - n2 * cos_t) / (n1 * cos_i + n2 * cos_t)
    rp = (n2 * cos_i - n1 * cos_t) / (n2 * cos_i + n1 * cos_t)
    return rs * rs, rp * rp, 1.0 - rs * rs, 1.0 - rp * rp, cos_t


def refract(d, nn, n1, n2):
    cos_i = -(d[0] * nn[0] + d[1] * nn[1])
    eta = n1 / n2
    k = 1.0 - eta * eta * (1.0 - cos_i * cos_i)
    if k <= 0.0:
        return None
    cos_t = math.sqrt(k)
    return (eta * d[0] + (eta * cos_i - cos_t) * nn[0],
            eta * d[1] + (eta * cos_i - cos_t) * nn[1])


def reflect(d, nn):
    dn = d[0] * nn[0] + d[1] * nn[1]
    return (d[0] - 2.0 * dn * nn[0], d[1] - 2.0 * dn * nn[1])


def intersect_seg(p, d, a, b, eps=1e-11):
    vx, vy = b[0] - a[0], b[1] - a[1]
    det = d[0] * (-vy) - d[1] * (-vx)
    if abs(det) < 1e-14:
        return None
    rx, ry = a[0] - p[0], a[1] - p[1]
    t = (rx * (-vy) - ry * (-vx)) / det
    u = (d[0] * ry - d[1] * rx) / det
    if t > eps and -1e-10 <= u <= 1.0 + 1e-10:
        return t, u
    return None


def trace_polygon_grating(verts, n_in, n_rays=400, ideal_ar=False, mirror_segs=None,
                          max_bounces=80, min_power=1e-5, theta_inc_deg=0.0):
    if mirror_segs is None:
        mirror_segs = set()
    N = len(verts)
    edges = []
    for i in range(N):
        a, b = verts[i], verts[(i + 1) % N]
        ex, ey = b[0] - a[0], b[1] - a[1]
        L = math.hypot(ex, ey)
        if L < 1e-14:
            continue
        edges.append((a, b, (ey / L, -ex / L), i in mirror_segs))
    z_min = min(v[1] for v in verts) - 0.3
    z_max = max(v[1] for v in verts) + 0.3
    th = math.radians(theta_inc_deg)
    d0 = (math.sin(th), math.cos(th))

    pol_out = {}
    for pol in ("TE", "TM"):
        eta_x = eta_z = lost = 0.0
        hist = {}
        for ir in range(n_rays):
            x0 = (ir + 0.5) / n_rays
            stack = [(x0, z_min, d0[0], d0[1], False, 1.0 / n_rays, 0)]
            while stack:
                px, pz, dx, dz, inside, w, bc = stack.pop()
                if w < min_power or bc > max_bounces:
                    lost += w
                    continue
                best_t = 1e9
                best_e = None
                bs = math.floor(px)
                for s in (bs - 1, bs, bs + 1):
                    for e in edges:
                        r = intersect_seg((px, pz), (dx, dz), (e[0][0] + s, e[0][1]), (e[1][0] + s, e[1][1]))
                        if r is not None and r[0] < best_t:
                            best_t = r[0]
                            best_e = e
                t_esc = 1e9
                if dz < -1e-12:
                    t_esc = (z_min - pz) / dz
                elif dz > 1e-12:
                    t_esc = (z_max - pz) / dz
                if best_e is None or t_esc < best_t:
                    eta_x += w * (d0[0] - dx)
                    eta_z += w * (d0[1] - dz)
                    ang = int(round(math.degrees(math.atan2(dx, dz))))
                    hist[ang] = hist.get(ang, 0.0) + w
                    continue
                hx, hz = px + best_t * dx, pz + best_t * dz
                normal, is_m = best_e[2], best_e[3]
                dn = dx * normal[0] + dz * normal[1]
                nn = (-normal[0], -normal[1]) if dn > 0 else normal
                if is_m:
                    rd = reflect((dx, dz), nn)
                    stack.append(((hx + 1e-9 * nn[0]) % 1.0, hz + 1e-9 * nn[1], rd[0], rd[1], inside, w, bc + 1))
                    continue
                n1, n2 = (n_in, 1.0) if inside else (1.0, n_in)
                Rs, Rp, Ts, Tp, ct = fresnel_RT(dn, n1, n2)
                R = Rs if pol == "TE" else Rp
                T = Ts if pol == "TE" else Tp
                if ideal_ar and ct is not None:
                    R, T = 0.0, 1.0
                if R > 1e-6:
                    rd = reflect((dx, dz), nn)
                    stack.append(((hx + 1e-9 * nn[0]) % 1.0, hz + 1e-9 * nn[1], rd[0], rd[1], inside, w * R, bc + 1))
                if T > 1e-6 and ct is not None:
                    td = refract((dx, dz), nn, n1, n2)
                    stack.append(((hx - 1e-9 * nn[0]) % 1.0, hz - 1e-9 * nn[1], td[0], td[1], not inside, w * T, bc + 1))
        pol_out[pol] = (eta_x, eta_z, lost, hist)

    eta_x = 0.5 * (pol_out["TE"][0] + pol_out["TM"][0])
    eta_z = 0.5 * (pol_out["TE"][1] + pol_out["TM"][1])
    lost = 0.5 * (pol_out["TE"][2] + pol_out["TM"][2])
    hist_avg = {}
    for k in set(pol_out["TE"][3]) | set(pol_out["TM"][3]):
        hist_avg[k] = 0.5 * (pol_out["TE"][3].get(k, 0.0) + pol_out["TM"][3].get(k, 0.0))
    return {
        "eta_x": eta_x, "eta_z": eta_z,
        "eta_x_TE": pol_out["TE"][0], "eta_x_TM": pol_out["TM"][0],
        "Theta_deg": math.degrees(math.asin(min(1.0, abs(eta_x)))),
        "lost": lost, "hist": hist_avg,
    }


def main():
    out = {"smooth_prism_noAR": [], "rough_prism_noAR": [], "rough_prism_idealAR": [], "champion_hist": {}}
    # Smooth-side right prism (no AR, no metal!) across n=1.10..1.50
    for n in [1.10, 1.14, 1.16, 1.18, 1.20, 1.22, 1.25, 1.29, 1.38, 1.46, 1.50]:
        tc = math.degrees(math.asin(1.0 / n))
        best = None
        for da in [0.1, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0]:
            a = tc + da
            H = math.tan(math.radians(a))
            r = trace_polygon_grating([(0.0, 0.0), (1.0, 0.0), (1.0, H)], n, n_rays=300)
            if best is None or abs(r["eta_x"]) > abs(best["eta_x"]):
                best = {**r, "n": n, "alpha_deg": a, "theta_c_deg": tc}
        del best["hist"]
        out["smooth_prism_noAR"].append(best)
        print(f"Smooth n={n:.2f} (tc={tc:5.2f}): a={best['alpha_deg']:5.2f} |eta_x|={abs(best['eta_x']):.4f} (Theta={best['Theta_deg']:.2f}) TE={best['eta_x_TE']:+.4f} TM={best['eta_x_TM']:+.4f} lost={best['lost']:.4f}")

    # Specific n=1.20, alpha=58.5 deg (champion geometry) ray-optics limit + exit histogram
    H = math.tan(math.radians(58.5))
    r_ch = trace_polygon_grating([(0.0, 0.0), (1.0, 0.0), (1.0, H)], 1.20, n_rays=500, max_bounces=100, min_power=1e-6)
    top_hist = sorted(r_ch["hist"].items(), key=lambda kv: -kv[1])[:12]
    out["champion_n120_a585"] = {k: v for k, v in r_ch.items() if k != "hist"}
    out["champion_n120_a585"]["top_angles"] = [{"theta_deg": a, "weight": w} for a, w in top_hist]
    print(f"\nn=1.20 a=58.5 ray limit: |eta_x|={abs(r_ch['eta_x']):.5f} (Theta={r_ch['Theta_deg']:.3f} deg) TE={r_ch['eta_x_TE']:+.5f} TM={r_ch['eta_x_TM']:+.5f} ez={r_ch['eta_z']:.5f} lost={r_ch['lost']:.2e}")
    for a, w in top_hist[:8]:
        print(f"  theta={a:+4d} deg (sin={math.sin(math.radians(a)):+.4f}): weight={w:.4f}")

    # Also n=1.18, alpha=58.2 deg ray-optics limit
    H18 = math.tan(math.radians(58.2))
    r_18 = trace_polygon_grating([(0.0, 0.0), (1.0, 0.0), (1.0, H18)], 1.18, n_rays=500, max_bounces=100, min_power=1e-6)
    top_hist18 = sorted(r_18["hist"].items(), key=lambda kv: -kv[1])[:12]
    out["champion_n118_a582"] = {k: v for k, v in r_18.items() if k != "hist"}
    out["champion_n118_a582"]["top_angles"] = [{"theta_deg": a, "weight": w} for a, w in top_hist18]
    print(f"\nn=1.18 a=58.2 ray limit: |eta_x|={abs(r_18['eta_x']):.5f} (Theta={r_18['Theta_deg']:.3f} deg) TE={r_18['eta_x_TE']:+.5f} TM={r_18['eta_x_TM']:+.5f} ez={r_18['eta_z']:.5f} lost={r_18['lost']:.2e}")

    # Comparison: rough-side right prism (no-AR and ideal-AR)
    for n in [1.5, 2.0, 2.4, 3.5]:
        best_no = best_ar = None
        for a in range(10, 65, 2):
            H = math.tan(math.radians(a))
            v = [(0.0, 0.0), (1.0, -H), (1.0, 0.0)]
            r0 = trace_polygon_grating(v, n, n_rays=150, ideal_ar=False)
            r1 = trace_polygon_grating(v, n, n_rays=150, ideal_ar=True)
            if best_no is None or abs(r0["eta_x"]) > abs(best_no["eta_x"]):
                best_no = {k: val for k, val in r0.items() if k != "hist"}; best_no.update({"n": n, "alpha_deg": a})
            if best_ar is None or abs(r1["eta_x"]) > abs(best_ar["eta_x"]):
                best_ar = {k: val for k, val in r1.items() if k != "hist"}; best_ar.update({"n": n, "alpha_deg": a})
        out["rough_prism_noAR"].append(best_no)
        out["rough_prism_idealAR"].append(best_ar)
        print(f"Rough n={n:.1f}: noAR={abs(best_no['eta_x']):.4f} (a={best_no['alpha_deg']}) | idealAR={abs(best_ar['eta_x']):.4f} (a={best_ar['alpha_deg']})")

    os.makedirs("data", exist_ok=True)
    with open(os.path.join("data", "ray_optics_summary.json"), "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
