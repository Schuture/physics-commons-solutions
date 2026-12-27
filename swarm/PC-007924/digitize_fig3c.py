"""
Reproducible digitization of Bougouin et al. (2024) PNAS Fig. 3C (c/U and ell/2R vs <tau_w>/tau_c).
Reads the cropped open-access PMC11046699 Fig. 3C image (path passed as argv[1])
and writes bougouin_fig3c_digitized.csv (default: next to this script, or argv[2]).
"""
import os, sys, csv
import numpy as np
from PIL import Image
from scipy.ndimage import label, center_of_mass

HERE = os.path.dirname(os.path.abspath(__file__))
if len(sys.argv) < 2:
    raise SystemExit("Usage: python3 digitize_fig3c.py <fig03c_crop.png> [out.csv]")
img_path = sys.argv[1]
out_path = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "bougouin_fig3c_digitized.csv")

im = np.array(Image.open(img_path))
R, G, B = im[:, :, 0].astype(float), im[:, :, 1].astype(float), im[:, :, 2].astype(float)
gray = im.mean(axis=2)

# Axis log10 calibration from detected minor tick marks (max residual < 0.2 px in x, < 2 px in y)
x_vals = np.array([1, 2, 3, 4, 5, 6, 7], float)
x_px = np.array([245.0, 371.0, 444.5, 496.5, 537.0, 570.0, 598.0])
mx, bx = np.polyfit(np.log10(x_vals), x_px, 1)

yu_vals = np.array([0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0])
yu_px = np.array([597.0, 549.0, 515.0, 489.0, 468.0, 449.0, 434.0, 420.0, 407.5, 326.0, 280.0, 244.0, 218.0, 196.0, 178.0, 162.0, 149.0, 136.0])
myu, byu = np.polyfit(np.log10(yu_vals), yu_px, 1)

yl_vals = np.array([0.1, 0.2, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0])
yl_px = np.array([1249.0, 1170.0, 1064.0, 1043.0, 1025.0, 1009.0, 996.0, 983.5, 903.0, 856.0, 822.0, 797.0, 775.0, 757.0, 742.5, 728.0])
myl, byl = np.polyfit(np.log10(yl_vals), yl_px, 1)

leg_y = [y for y in range(440, 560) if (gray[y, 650:900] < 100).sum() > 200]
is_blue = (B - R > 40) & (B > 90)
is_green = (G - R > 25) & (G > 70) & (B < 120)
is_col = is_blue | is_green

def classify_shape(sl_crop, area):
    ys, xs = np.where(sl_crop)
    y0, y1 = ys.min(), ys.max()
    x0, x1 = xs.min(), xs.max()
    h = max(y1 - y0, 1)
    top = sl_crop[y0:y0 + max(1, h // 4), x0:x1 + 1].sum()
    bot = sl_crop[y1 - max(1, h // 4):y1 + 1, x0:x1 + 1].sum()
    ratio = (top + 1.0) / (bot + 1.0)
    if area > 1100:
        return "square_R5"
    if ratio < 0.55:
        return "tri_up_R17"
    elif ratio > 1.8:
        return "tri_down_R3"
    return "square_R5_or_occluded"

rows = []
for pname, y0, y1, my, by in [("c_over_U", 130, 675, myu, byu), ("ell_over_2R", 685, 1246, myl, byl)]:
    mask = is_col[y0:y1, 225:950].copy()
    if pname == "c_over_U":
        y_leg = (leg_y[0] - 5) if leg_y else 544
        mask[(y_leg - y0):, (600 - 225):] = False
    lab, nlab = label(mask)
    for k in range(1, nlab + 1):
        sl = (lab == k)
        area = int(sl.sum())
        if area < 300:
            continue
        ys, xs = np.where(sl)
        w, h = xs.max() - xs.min(), ys.max() - ys.min()
        cy, cx = center_of_mass(sl)
        cx_f, cy_f = cx + 225, cy + y0
        rgb = im[y0:y1, 225:950][sl].mean(axis=0)
        shape = classify_shape(sl, area)
        r, g, b = rgb
        if g > b and g - r > 20:
            color_group = "0.39"
        elif b < 130:
            color_group = "0.405_or_0.415_dark"
        elif r > 15:
            color_group = "0.425_or_0.405_bright"
        else:
            color_group = "0.405_or_0.415"
        rows.append(dict(
            quantity=pname,
            tw_over_tc=round(float(10 ** ((cx_f - bx) / mx)), 3),
            value=round(float(10 ** ((cy_f - by) / my)), 3),
            shape=shape,
            color_group=color_group,
            blob_area_px=area,
            bbox_w=int(w),
            bbox_h=int(h),
            r=round(float(r), 1), g=round(float(g), 1), b=round(float(b), 1),
            merged_or_occluded=int(w > 55 or h > 55 or area < 600),
        ))

rows.sort(key=lambda d: (d["quantity"], d["tw_over_tc"]))
with open(out_path, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    writer.writeheader()
    writer.writerows(rows)
print(f"Wrote {len(rows)} rows to {out_path}")
