"""Draw the two spline error histories from results_spline.json as a static SVG."""
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
COLORS = {70: "#006685", 25: "#ae490c"}
INK = "#162f45"
MUTED = "#465d6d"


def render(data):
    elements = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="390" '
        'viewBox="0 0 1080 390" role="img" aria-labelledby="title desc">',
        '<title id="title">M1 spline error by normal update count</title>',
        '<desc id="desc">With f equal to 0.004 the profile reaches the endpoint '
        'earlier on 70 than on 25 knots. At three quarters of each grid estimate '
        'both errors decrease over 800 updates. Axis ranges differ.</desc>',
        '<rect width="1080" height="390" fill="white"/>',
        '<g font-family="DejaVu Sans,Arial,sans-serif">',
    ]

    def text(x, y, string, color=INK, size=16, weight=400, anchor="start"):
        elements.append(f'<text x="{x:.2f}" y="{y:.2f}" fill="{color}" '
                        f'font-size="{size}" font-weight="{weight}" '
                        f'text-anchor="{anchor}">{string}</text>')

    def line(x1, y1, x2, y2, color, width=1, dash="none"):
        elements.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" '
                        f'y2="{y2:.2f}" stroke="{color}" stroke-width="{width}" '
                        f'stroke-dasharray="{dash}"/>')

    grids = sorted(data["grids"], key=lambda g: -g["n_x"])
    text(36, 34, "Weighted profile error", size=21, weight=700)
    for grid, x in zip(grids, (716, 886)):
        n = grid["n_x"]
        line(x, 28, x+45, 28, COLORS[n], 3.5, "none" if n == 70 else "8 4")
        text(x+56, 34, f"{n} points", size=17)
    line(36, 52, 1044, 52, "#cad7df")
    panels = [
        ("original_f", 81, "Original step  ·  f = 0.004", 20, 1.88, (0, 0.4, 0.8, 1.2, 1.6)),
        ("fraction_0.75", 613, "Reduced step  ·  75% of each grid estimate", 800, 0.31, (0, 0.1, 0.2, 0.3)),
    ]
    for key, left, title, xmax, ymax, ticks in panels:
        right = left + 424
        x = lambda k: left + 424*k/xmax
        y = lambda value: 318 - 210*value/ymax
        text(left, 87, title, size=17, weight=700)
        for level in ticks:
            line(left, y(level), right, y(level), "#dce5eb" if level else "#7b909e")
            text(left-12, y(level)+5, f"{level:.1f}", MUTED, 15, anchor="end")
        for k in range(0, xmax+1, xmax//4):
            line(x(k), 318, x(k), 323, "#7b909e")
            text(x(k), 343, str(k), MUTED, 15, anchor="middle")
        text((left+right)/2, 375, "Normal updates", MUTED, 16, anchor="middle")
        for grid in grids:
            n = grid["n_x"]
            run = grid[key]
            errors = run["error_by_updates"]
            # Show every early step, then one point per ~2 display pixels.
            stride = max(1, xmax // 200)
            points = " ".join(f"{x(i):.2f},{y(errors[i]):.2f}" for i in range(0, xmax+1, stride))
            dash = "none" if n == 70 else "8 4"
            elements.append(f'<polyline points="{points}" fill="none" stroke="{COLORS[n]}" '
                            f'stroke-width="3.2" stroke-linejoin="round" stroke-dasharray="{dash}"/>')
            mark = run["first_all_at_end_after_updates"] if key == "original_f" else xmax
            if mark is None or mark > xmax:
                continue
            xi, yi = x(mark), y(errors[mark])
            elements.append(f'<circle cx="{xi:.2f}" cy="{yi:.2f}" r="5" fill="{COLORS[n]}" '
                            'stroke="white" stroke-width="1.6"/>')
            if key == "original_f":
                text(xi, yi-11, f"k = {mark}", COLORS[n], 15, 700, "middle")
            else:
                text(xi-6, yi-13, f"{errors[mark]:.5f}", COLORS[n], 15, 700, "end")
    return "\n".join(elements + ["</g>", "</svg>", ""])


if __name__ == "__main__":
    data = json.loads((ROOT / "results_spline.json").read_text())
    (ROOT / "spline_steps.svg").write_text(render(data), encoding="utf-8")
