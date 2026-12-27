"""Assemble discovery provenance by exact matching to the output of each batch."""

import json, sys, glob, ast
from pathlib import Path
from collections import Counter, defaultdict

p = Path(".tmp")
D = Path("submission")


def read(file):
    for line in Path(file).read_text().splitlines():
        if line.strip():
            yield json.loads(line)


def key(r):
    return json.dumps(r, separators=(",", ":"))


records = {}
status = {}
runs = {}
patterns = [
    "r*",
    "o*",
    "bridge*",
    "w[0-9]*",
    "m[0-9]*",
    "nt[0-9]*",
    "sp[0-9]*",
    "b[0-9][0-9]",
    "br[0-9]*",
    "ag[0-9]*",
    "fi[0-9]*",
    "dc[0-9]*",
    "j[0-9]*",
]
for fn in sorted(f for pat in patterns for f in p.glob(pat + "/passed.jsonl")):
    folder = fn.parent
    src = folder.name
    logs = {}
    for log in [folder / "log", folder / "log.jsonl"]:
        if not log.exists():
            continue
        summary = Counter()
        for s in read(log):
            if len(s) == 3:
                z, tag, m = s
                k = tuple(z)
            else:
                B, n, tag, m = s
                k = (*B, n)
            if tag == "OK":
                logs[k] = m
            summary[tag] += 1
        status[src] = dict(summary)
    for r in read(fn):
        t, n, h, B = r[:4]
        if t in ("th", "tl", "ch", "cl"):
            k = (*B, n, t, r[5], r[6])
        elif t == "a":
            k = (*B, n, *r[5:8])
        elif t == "f" and src.startswith("dc"):
            k = (*B, n, r[5])
        elif t in ("wl", "wh", "dl", "dh", "pl", "ph"):
            k = (*B, n, t, *r[5:9])
        elif t == "g":
            k = (*B[:2], r[-1], n)
        elif t == "b":
            k = (*B[:2], r[5], r[6], n)
        elif t in ["xl", "xh", "rl", "rh", "yl", "yh"] and src[1:].isdigit() and int(src[1:]) < 32:
            k = (*B, n * 10 + ["xl", "xh", "rl", "rh", "yl", "yh"].index(t))
        else:
            k = (*B, n)
        records.setdefault(key(r), (src, logs.get(k)))
for src in [
    "seed",
    "caps11",
    "caps15",
    "pole9",
    "pole11",
    "rim25",
    "rim29",
    "rim31",
    "ope6",
    "s25",
    "s29",
    "s31w",
    "s33y",
    "s35w",
    "s37y",
    "s39w",
    "s39y",
    "s41w",
    "s41y",
]:
    filename = p / (src + ".jsonl")
    if not filename.exists():
        continue
    for r in read(filename):
        t, n, h, B = r[:4]
        output = src if src != "ope6" else "ope" + ("1" if n == 11 else str(n))
        raw = p / (output + ".out")
        info = None
        if raw.exists():
            for text in raw.read_text().splitlines():
                try:
                    if src == "seed":
                        z = ast.literal_eval(text[: text.index(")") + 1])
                        matched = B == [round(v * 1.0e8) for v in z] and "OK" in text
                    elif src.startswith("pole"):
                        matched = (
                            B[2:] == [round(float(v) * 1.0e8) for v in text.split()[1:3]]
                            and "OK" in text
                        )
                    elif src.startswith("caps"):
                        matched = (
                            B[:3] == [round(float(v) * 1.0e8) for v in text.split()[2:5]]
                            and "OK" in text
                        )
                    elif src.startswith("rim"):
                        matched = str(B) in text and text.startswith("test")
                    elif src == "ope6":
                        matched = str(B) in text and " %s %d OK" % (t, r[5]) in text
                    else:
                        matched = str(B) in text and "OK" in text
                    if matched:
                        info = text
                except Exception:
                    pass
        records.setdefault(key(r), (src, info))
T = []
for data in (
    "certificates",
    "ope",
    "extension",
    "stress",
    "intervals",
    "spectral",
    "solo",
    "supplement",
    "angle",
):
    count = Counter()
    for i, r in enumerate(read(D / (data + ".jsonl")), 1):
        src, info = records.get(key(r), (None, None))
        if not src and r[0] == "f":
            src, info = records.get(key(r[:5]), (None, None))
        if not info:
            print("missing", data, i, src, r[:4], r[5:7] if r[0] not in ("g", "c") else "")
        count[src] += 1
        T.append([data, i, src, info])
    print(data, len(count), dict(count))
if "save" in sys.argv:
    assert all(x and y for _, _, x, y in T)
    (D / "output" / "provenance.jsonl").write_text(
        "".join([json.dumps(r, separators=(",", ":")) + "\n" for r in T])
    )
    (D / "output" / "batches.json").write_text(json.dumps(status, indent=2) + "\n")
