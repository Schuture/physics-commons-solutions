#!/usr/bin/env python3
"""Optional paper renderer. Python 3 and Tectonic with standard TeX packages."""
import argparse
import csv
import os
from pathlib import Path
import re
import shutil
import subprocess

DIR = Path(__file__).resolve().parent
SUB = DIR.parent
ROOT = SUB.parent
SECTIONS = [
    ("NOTES", "Main result and proof"),
    ("SORTER", "Appendix A  /  Conventional sorting"),
    ("MIXING", "Appendix B  /  Optical design"),
    ("FRINGES", "Appendix C  /  Dark fringes"),
    ("CROSSOVER", "Appendix D  /  Exponential widths"),
    ("PRECISION", "Appendix E  /  Precision"),
    ("CERTIFICATES", "Appendix F  /  Certified examples"),
    ("BENCH", "Appendix G  /  Three-mode recipe"),
    ("LOG_LAW", "Appendix H  /  Independent short proof"),
    ("PORTS", "Appendix I  /  Minimum outcomes"),
    ("BACKGROUND", "Appendix J  /  Diffuse background"),
    ("COLLECTIVE", "Appendix K  /  Collective advantage"),
    ("TRANSITION", "Appendix L  /  Quantum risk curve"),
    ("CAMERA_LIMIT", "Appendix M  /  Camera risk curve"),
    ("BLOCKS", "Appendix N  /  Grouping photons"),
    ("FIELD", "Appendix O  /  Camera field of view"),
]


def chart():
    with (SUB/"quarter.csv").open() as fp:
        rows = list(csv.DictReader(fp))
    with (SUB/"ports_quarter.csv").open() as fp:
        for row, ports in zip(rows, csv.DictReader(fp), strict=True):
            assert (row["m"], row["Delta"], row["tau"]) == (ports["m"], ports["Delta"], ports["tau"])
            row["Q_upper"] = ports["Q_upper"]
    # y is the log photon count in base 10. Round outwards to 0.01.
    def mark(s, top=False):
        v = len(str(int(s)**100))-1+int(top)
        return f"{v//100}.{v%100:02d}"
    out = [r"""\begin{center}
\begin{tikzpicture}[x=.56in,y=.061in,font=\sffamily\small]
\fill[Pale] (.42,1.4) rectangle (10.57,34.9);
\foreach \y in {3,8,13,18,23,28,33}{
 \draw[Grid,thin] (.42,\y)--(10.57,\y);
 \node[left,Muted] at (.39,\y) {$10^{\y}$};
}
\foreach \x in {1,...,10}{\node[below,Muted] at (\x,1.5) {\x};}
\node[anchor=west,Ocean,font=\sffamily\bfseries\small] at (.75,30.0) {Quantum};
\draw[Ocean,line width=3pt] (1,26.5)--(1.55,26.5);
\node[anchor=west,Camera,font=\sffamily\bfseries\small] at (2.25,30.0) {Camera};
\draw[Camera,line width=3pt] (2.5,26.5)--(3.05,26.5);
\node[below,Muted] at (5.5,-1.1) {Number of nonconstant coefficients};
"""]
    for row in rows:
        m = int(row["m"])
        for label, dx, color in [("Q", -0.13, "Ocean"), ("D", 0.13, "Camera")]:
            x = m+dx
            lo, hi = mark(row[label+"_lower"]), mark(row[label+"_upper"], True)
            out.append(fr"\draw[{color}, line width=3.6pt] ({x:.2f},{lo})--({x:.2f},{hi});")
            for y in [lo, hi]:
                out.append(fr"\draw[{color}, line width=.65pt] ({x-.081:.3f},{y})--({x+.081:.3f},{y});")
    out += [r"\end{tikzpicture}", r"\end{center}"]
    return "\n".join(out)


def escape(s):
    return re.sub(r'([#_&%])', r'\\\1', s)


def inline(line):
    pat = r"(\$[^$]*\$|\*\*.*?\*\*|\*[^*]+\*|\x60[^\x60]+\x60|\[.*?\]\(.*?\))"
    out = []
    for i, seg in enumerate(re.split(pat, line)):
        if not i % 2:
            out.append(escape(seg))
        elif seg[0] == "$":
            out.append(seg)
        elif seg.startswith("**"):
            out.append(r"\textbf{"+inline(seg[2:-2])+"}")
        elif seg[0] == "*":
            out.append(r"\emph{"+inline(seg[1:-1])+"}")
        elif seg[0] == chr(96):
            out.append(r"{\small\ttfamily "+escape(seg[1:-1])+"}")
        else:
            label, url = seg[1:-1].split("](")
            if url.startswith("https:"):
                out.append(r"\href{"+url.replace("#",r"\#")+"}{"+inline(label)+"}")
            elif url.endswith(".md"):
                out.append(r"\hyperlink{"+url[:-3].replace("_","")+"}{"+(dict(SECTIONS)[url[:-3]].split("  /  ")[0] if label == url else inline(label))+"}")
            else:
                out.append(r"{\small\ttfamily "+escape(label)+"}")
    return "".join(out)


def convert(stem, heading):
    lines = (SUB/(stem+".md")).read_text().splitlines()
    out = [r"\chaptername{"+heading+"}{"+stem.replace("_","")+"}"]
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        i += 1
        line = line.replace(" The typeset version is [thresholds.pdf](thresholds.pdf).", "")
        if line.startswith("**Literature comparison"):
            out.append(r"\Needspace{10\baselineskip}")
        if line == "$$":
            start = i
            while lines[i].strip() != "$$":
                i += 1
            math = " ".join(l.strip() for l in lines[start:i])
            i += 1
            tag = re.search(r"\\tag\{([^}]+)\}", math)
            number = tag[0] if tag else ""
            width = ".877" if tag else ".992"
            math = math.replace(number, "") if number else math
            out.append(r"\showeq{"+width+"}{"+math+"}{"+number+"}")
        elif line.startswith("#"):
            mark, title = line.split(" ", 1)
            cmd = ["", "section", "subsection", "subsubsection"][len(mark)]
            out.append("\\"+cmd+"*{"+inline(title)+"}")
            if stem == "BENCH" and mark == "#":
                out.append((DIR/"bench.tex").read_text())
            if stem == "PORTS" and title.startswith("6. Five"):
                out.append((DIR/"five.tex").read_text())
        elif line.startswith("|"):
            table = []
            while line.startswith("|"):
                table.append([inline(x.strip()) for x in line.strip("|").split("|")])
                line = lines[i].strip()
                i += 1
            out += [r"\begin{center}\resizebox{\linewidth}{!}{\begin{tabular}{@{}rrrrrr@{}}\toprule",
                    " & ".join(table[0])+r"\\\midrule"]
            out += [" & ".join(row)+r"\\" for row in table[2:]]
            out += [r"\bottomrule\end{tabular}}\end{center}"]
        elif line.startswith(chr(96)*3):
            out.append(r"\begin{small}\begin{verbatim}")
            while lines[i].strip() != chr(96)*3:
                out.append(lines[i])
                i += 1
            i += 1
            out.append(r"\end{verbatim}")
            out.append(r"\end{small}")
        elif line.startswith("- "):
            out.append(r"\par\hangindent=1.28em\makebox[1.28em][l]{\color{Ocean}\textbullet}"+inline(line[2:])+r"\par")
        else:
            out.append(inline(line))
    return "\n".join(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tex-only", action="store_true")
    parser.add_argument("--cached", action="store_true")
    parser.add_argument("--outdir", type=Path, default=ROOT/".tmp"/"paper-render")
    args = parser.parse_args()
    dest = args.outdir.resolve()
    dest.mkdir(parents=True, exist_ok=True)
    (dest/"chart.tex").write_text(chart())
    body = "\n\n".join(convert(*section) for section in SECTIONS)
    doc = (DIR/"preamble.tex").read_text()+"\n"+body+"\n\\end{document}\n"
    (dest/"thresholds.tex").write_text(doc)
    # Reuse the two exact formulas from the proof in both print formats.
    section = (SUB/"PORTS.md").read_text().split("## 6. Five detectors")[1]
    rotation, readout = section.split("$$")[1:4:2]
    for key, formula in [("rotation", rotation), ("readout", readout)]:
        (dest/(key+".tex")).write_text(r"\[" + formula + r"\]")
    (dest/"five.tex").write_text((DIR/"five.tex").read_text())
    common = doc.split(r"\thispagestyle{empty}")[0] + "\n"
    common = common.replace(r"\hyperlink{start}{\sffamily\small Contents}",r"\hyperlink{recipe}{\sffamily\small Receiver setup}")
    common = common.replace(r"\sffamily\small Main theorem", r"\sffamily\small Summary")
    common += r"\setlength{\parskip}{4.1pt plus .6pt minus .8pt}"+"\n"
    proof = convert("LOG_LAW","One-exposure resolution  /  Logarithmic proof")
    proof = proof.replace(r"\hyperlink{NOTES}{Main result and proof}", r"the main proof in \texttt{thresholds.pdf}")
    card = (DIR/"recipe.tex").read_text()
    short = (DIR/"brief.tex").read_text()+"\n"+proof+"\n"+card
    for name,body in [('brief',short),('receiver_card',card)]:
        (dest/(name+".tex")).write_text(common+body+"\n\\end{document}\n")
    if args.tex_only:
        return
    for name in ("thresholds", "brief", "receiver_card"):
        args_t = ["tectonic", "--keep-logs", name+".tex"]
        if args.cached:
            args_t.insert(1, "--only-cached")
        subprocess.run(args_t, cwd=dest, check=True, env=os.environ.copy())
        shutil.copyfile(dest/(name+".pdf"), SUB/(name+".pdf"))


if __name__ == "__main__":
    main()

