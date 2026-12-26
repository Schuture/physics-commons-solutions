#!/usr/bin/env python3
"""Read two points across the jump in the right panel of Dillon et al. Fig. 6.

Source: B. S. Dillon, S. Chiesa and R. T. Scalettar, Phys. Rev. B 82,
184421 (2010), p. 184421-4, https://doi.org/10.1103/PhysRevB.82.184421
Author copy: https://scalettar.physics.ucdavis.edu/publications/PhysRevB.82.184421.pdf

Default: map the recorded vector graphic coordinates to the axis scales.
Optionally pass that PDF as an argument to verify the coordinates with PyMuPDF.
Only coordinates local to this version of the figure are used. No network needed.
These are graphical readings, not estimates of the authors' sampling precision.
"""
import argparse
import math
from pathlib import Path

# PDF points in PyMuPDF coordinates, origin at the top left. The frame
# corresponds to (D=0, D=2, V=1, V=0). Markers are box centers, not edges.
FRAME = (186.313, 253.759, 71.487, 175.964)
CENTERS = (
    ("increasing", 223.4165, 173.2775),
    ("increasing", 226.7895, 83.6216),
    ("decreasing", 223.4170, 173.2480),
    ("decreasing", 226.7900, 83.4426),
)


def readout(frame, centers):
    x0, x2, y1, y0 = frame
    for branch, x, y in centers:
        yield branch, 2*(x-x0)/(x2-x0), (y0-y)/(y0-y1)


def center(rect):
    return ((rect.x0 + rect.x1)/2, (rect.y0 + rect.y1)/2)


def check_pdf(path):
    import pymupdf
    with pymupdf.open(path) as doc:
        page = doc[3]
        drawings = page.get_drawings()
    axes = [d["rect"] for d in drawings if d["rect"].x0 > 180
            and d["rect"].y1 < 180 and 67 < d["rect"].width < 68
            and 104 < d["rect"].height < 105]
    if not axes:
        raise ValueError("Expected Fig. 6 frame not found. Check the PDF edition.")
    box = axes[0]
    frame = (box.x0, box.x1, box.y0, box.y1)
    assert all(abs(x-y) < 0.001 for x, y in zip(frame, FRAME))
    squares = [center(item[1]) for d in drawings for item in d["items"]
               if item[0] == "re" and 2.5 < item[1].width < 2.6
               and 2.5 < item[1].height < 2.6]
    circles = [center(d["rect"]) for d in drawings if d["fill"] == (1., 0., 0.)
               and 1.4 < d["rect"].width < 1.5 and 1.4 < d["rect"].height < 1.5]
    for branch, x, y in CENTERS:
        points = squares if branch == "increasing" else circles
        assert min(math.hypot(u-x, v-y) for u,v in points) < 0.001
    print("Frame and four marker centers match the specified PDF within 0.001 PDF point.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path, nargs="?")
    args = parser.parse_args()
    if args.pdf:
        check_pdf(args.pdf)
    for branch, D, V in readout(FRAME, CENTERS):
        print(f"Fig. 6 {branch:10s}  D ~ {D:.2f}  V ~ {V:.3f}")
