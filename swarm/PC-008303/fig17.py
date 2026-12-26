"""Read the dashed reference line in Boettinger et al., Fig. 17 near 10 MPa.

Source: https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=853388 (p. 44).
Coordinates are PDF points from the upper left, y increasing downwards.
The default calculation uses only the two bracketing y ticks, the 10 MPa
tick and the short black segment that crosses it. To check the inputs against
the cited PDF, install PyMuPDF and run 'python3 fig17.py path/to/paper.pdf'.
"""

from __future__ import annotations

import math
import sys

# x at 10 MPa, y at 10^-10 and 10^-9 s^-1, then endpoints x1,y1,x2,y2.
POINTS = (292.558624, 244.888794, 187.590942,
          292.542114, 224.984985, 294.821533, 223.665100)


def read_rate(points=POINTS):
    """Interpolate inside the dash and use the log-spaced y axis."""
    x, ylo, yhi, x1, y1, x2, y2 = points
    if not (x1 <= x <= x2 and yhi < y2 < y1 < ylo):
        raise ValueError("The target point must be inside the selected dash and decade")
    y = y1 + (x - x1) * (y2 - y1) / (x2 - x1)
    return 10.0 ** (-10.0 + (ylo - y) / (ylo - yhi))


def extract_points(pdf_file):
    """Optional source check. Select the major ticks by length and the dash by position."""
    import pymupdf

    with pymupdf.open(pdf_file) as doc:
        segments = [(a, b) for path in doc[43].get_drawings()
                    if path["color"] == (0, 0, 0)
                    for item in path["items"] if item[0] == "l"
                    for a, b in [item[1:3]]]
    xticks = sorted(a.x for a, b in segments if a.x == b.x and 6 < b.y-a.y < 9)
    yticks = sorted((a.y for a, b in segments if a.y == b.y and 6 < a.x-b.x < 9),
                    reverse=True)
    if len(xticks) != 2 or len(yticks) != 5:
        raise ValueError("Expected the two x and five y major ticks of NIST Fig. 17")
    x = xticks[1]
    ylo, yhi = yticks[1:3]
    [(a, b)] = [(a, b) for a, b in segments if a.x <= x <= b.x and yhi < b.y < a.y < ylo]
    return x, ylo, yhi, a.x, a.y, b.x, b.y


if __name__ == "__main__":
    if len(sys.argv) > 1:
        coords = extract_points(sys.argv[1])
        print("Coordinates from Fig. 17", coords)
        if not all(math.isclose(x, y, abs_tol=0.002) for x, y in zip(coords, POINTS)):
            raise ValueError("Check that the PDF is the NIST manuscript cited above")
        print("Plot value from PDF", read_rate(coords), "s^-1")
    print("Plot value from recorded coordinates", read_rate(), "s^-1")
