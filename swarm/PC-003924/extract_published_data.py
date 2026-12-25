#!/usr/bin/env python3
"""
Provenance script extracting exact vector-PDF data from:
  1. arXiv:2207.00491 (Scalliet, Guiselin, Berthier, PRX 2022): fig18.pdf panels (c) & (d), fig2.pdf panel (b).
  2. arXiv:2310.16935 (Herrero & Berthier, PRL 2024): figure2.pdf panel (b) 2D z(T).

Usage:
  python3 extract_published_data.py /path/to/papers_dir
where papers_dir contains 2207.00491/ and 2310.16935/ unpacked arXiv e-print sources.
Outputs data/published_scalliet2022.json and data/hb2024_z2d.json (already committed for offline repro).
"""
import json, math, os, re, sys, zlib
import numpy as np


def get_stream0(path):
    data = open(path, "rb").read()
    m = re.search(rb"stream\r?\n(.*?)\r?\nendstream", data, re.S)
    return zlib.decompress(m.group(1)).decode("latin1")


def parse_polylines(seg):
    tokens = re.findall(r"([-\d.]+)\s+([-\d.]+)\s+([ml])", seg)
    polys, cur = [], []
    for x, y, op in tokens:
        pt = (float(x), float(y))
        if op == "m":
            if cur:
                polys.append(cur)
            cur = [pt]
        else:
            cur.append(pt)
    if cur:
        polys.append(cur)
    return polys


def extract_scalliet_fig18(pdf_path):
    s = get_stream0(pdf_path)
    # Panel (c): linear x in [0,40], log10(P) in [-5,0]
    cx0, cx1, cy_bot, cy_top = 317.598, 702.684, 400.562, 15.492
    # Panel (d): log10(t/tau_alpha) in [-5,1], log10(<ell>) calibrated by ticks at 1 and 10
    dx0, dx1 = 66.395, 716.965
    y1, y10 = 814.508, 621.520
    dec_y = y1 - y10

    def map_d(x, yneg):
        t = 10.0**(-5.0 + (x - dx0) / (dx1 - dx0) * 6.0)
        ell = 10.0**((y1 - (-yneg)) / dec_y)
        return [float(t), float(ell)]

    def map_c(x, yneg):
        ell = (x - cx0) / (cx1 - cx0) * 40.0
        p = 10.0**(-5.0 + (cy_bot - (-yneg)) / (cy_bot - cy_top) * 5.0)
        return [round(float(ell), 3), float(p)]

    out_d = {}
    # T=0.15 filled squares (exclude legend box at x<200, ell>20)
    sqs = re.findall(r"([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+re\s+f", s[58379:58971])
    out_d["0.15"] = [p for p in (map_d(float(x) + float(w) / 2, -(float(y) + float(h) / 2)) for x, y, w, h in sqs)
                     if not (p[0] < 1e-3 and p[1] > 20.0)]
    # T=0.125 open squares
    osqs = re.findall(r"([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+re\s+S", s[58971:61365])
    out_d["0.125"] = [map_d(float(x) + float(w) / 2, float(y) + float(h) / 2)
                      for x, y, w, h in osqs if not (float(x) + float(w) / 2 < 260 and abs(float(y) + float(h) / 2) < 600)]
    # Polylines for T=0.11, 0.095, 0.0853, 0.0775
    for T, a, b in [("0.11", 61365, 64979), ("0.095", 64979, 68661), ("0.0853", 68661, 71537), ("0.0775", 71537, 73146)]:
        dp = max(parse_polylines(s[a:b]), key=len)
        out_d[T] = [map_d(x, y) for x, y in dp]

    # Panel (c) P(ell, t) at T=0.095
    out_c = {}
    for label, a, b in [("t=2.4e5", 1652, 1996), ("t=2.4e6", 5029, 5607), ("t=1e7", 6623, 10411)]:
        if label == "t=1e7":
            pts = []
            for p in parse_polylines(s[a:b]):
                cx = sum(x for x, _ in p) / len(p)
                cy = sum(y for _, y in p) / len(p)
                if cx > 630 and cy < 150:
                    continue
                ell = (cx - cx0) / (cx1 - cx0) * 40.0
                log10P = -5.0 + (cy_bot - cy) / (cy_bot - cy_top) * 5.0
                pts.append([round(ell, 3), float(10.0**log10P)])
            out_c[label] = pts
        else:
            dp = max(parse_polylines(s[a:b]), key=len)
            out_c[label] = [map_c(x, y) for x, y in dp]
    return {"chord_mean": out_d, "chord_dist_T0095": out_c}


def extract_scalliet_fig2b(pdf_path):
    s = get_stream0(pdf_path)
    x0, x1, y0, y1 = 105.891, 173.641, 93.824, 3.676

    def map_pt(x, yneg):
        invT = 3.0 + (x - x0) / (x1 - x0) * 12.0
        lr = (y0 - (-yneg)) / (y0 - y1) * 12.0
        return [1.0 / invT, invT, lr, 3.0 * (10.0**lr)]

    sqs = re.findall(r"([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+re\s+S", s[36806:39800])
    data = [map_pt(float(x) + float(w) / 2, float(y) + float(h) / 2) for x, y, w, h in sqs
            if not (abs(float(x) + float(w) / 2 - 135.84) < 1.0 and abs(float(y) + float(h) / 2 + 12.42) < 1.0)]
    data.sort(key=lambda r: r[1])

    tts = []
    for blk in s[39800:41653].split("S Q"):
        pairs = [(float(a), float(b)) for a, b in re.findall(r"([-\d.]+)\s+([-\d.]+)", blk)]
        xs_b = [p[0] for p in pairs if 105 < p[0] < 175]
        ys_b = [p[1] for p in pairs if -95 < p[1] < -2]
        if len(pairs) >= 4 and xs_b and ys_b:
            cx, cy = 0.5 * (min(xs_b) + max(xs_b)), 0.5 * (min(ys_b) + max(ys_b))
            if cx > 130 and cy > -20:
                continue
            r = map_pt(cx, cy)
            if r[2] < 9.0:
                tts.append(r)
    tts.sort(key=lambda r: r[1])

    arr_pairs = re.findall(r"([-\d.]+)\s+([-\d.]+)\s+[ml]", s[36122:36806])
    arr_pts = [map_pt(float(x), float(y)) for x, y in arr_pairs]
    p_arr = np.polyfit([r[1] for r in arr_pts], [r[2] for r in arr_pts], 2)
    all_invT = np.array([r[1] for r in data + tts])
    all_lr = np.array([r[2] for r in data + tts])
    ord_ = np.argsort(all_invT)
    all_invT, all_lr = all_invT[ord_], all_lr[ord_]
    tau_est = {}
    for T in [0.15, 0.125, 0.11, 0.095, 0.0853, 0.0775]:
        invT = 1.0 / T
        lr_i = float(np.interp(invT, all_invT, all_lr))
        lr_c = float(np.polyval(p_arr, invT))
        lr_use = lr_c if invT > 11.8 else lr_i
        tau_est[str(T)] = {"log10_tau_over_tauo": lr_i, "log10_tau_over_tauo_curve": lr_c, "tau_alpha": float(3.0 * 10.0**lr_use)}
    return tau_est, data, tts


def extract_hb_fig2b(pdf_path):
    s = get_stream0(pdf_path)
    x0, dx = 145.035, 24.509
    y25, dy_per_z = 93.387, (93.387 - 18.117) / 10.0
    m = re.search(r"0\.121569\s+0\.466667\s+0\.705882\s+RG\s+1\.5\s+w.{0,600}", s[30000:34000], re.S)
    pts = [(float(x), float(y)) for x, y in re.findall(r"([-\d.]+)\s+([-\d.]+)\s+[ml]", m.group(0))][:14]
    out = []
    for x, y in pts:
        r = (x - x0) / dx
        out.append({"T": round(0.2 / r, 5), "To_over_T": round(r, 4), "z_HB": round(2.5 + (y25 - y) / dy_per_z, 3)})
    return out


def main():
    if len(sys.argv) < 2:
        print("Usage: python3 extract_published_data.py /path/to/papers_dir")
        sys.exit(1)
    pdir = sys.argv[1]
    base = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(base, "data"), exist_ok=True)
    f18 = extract_scalliet_fig18(os.path.join(pdir, "2207.00491", "fig18.pdf"))
    tau, data, tts = extract_scalliet_fig2b(os.path.join(pdir, "2207.00491", "fig2.pdf"))
    json.dump({"tau_alpha_2d": tau, "fig2b_data": data, "fig2b_tts": tts, "fig18": f18},
              open(os.path.join(base, "data", "published_scalliet2022.json"), "w"), indent=2)
    hb = extract_hb_fig2b(os.path.join(pdir, "2310.16935", "figure2.pdf"))
    json.dump(hb, open(os.path.join(base, "data", "hb2024_z2d.json"), "w"), indent=2)
    print("Extracted published_scalliet2022.json and hb2024_z2d.json cleanly.")


if __name__ == "__main__":
    main()
