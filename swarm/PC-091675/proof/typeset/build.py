"""Make submission/proof.pdf using Pandoc and Tectonic. Run from the project root."""

from pathlib import Path
import shutil
import subprocess

source = Path(__file__).resolve().parent
submission = source.parent
output = submission.parent / ".tmp" / "paper"
output.mkdir(parents=True, exist_ok=True)


def convert(md_text):
    return subprocess.run(
        ["pandoc", "-f", "markdown+tex_math_dollars", "-t", "latex", "--wrap=none"],
        input=md_text, encoding="utf-8", capture_output=True, check=True
    ).stdout


notes = (submission / "NOTES.md").read_text(encoding="utf-8").split("\n", 1)[1]
notes = notes.replace("## ", "# ")
notes = notes.replace("[The alternative proof](geometry.md)", "The alternative proof in Appendix I")
notes = notes.replace("[the verification record](replay/README.md)", "the accompanying verification record")
appendix = (submission / "geometry.md").read_text(encoding="utf-8").split("\n", 1)[1]
appendix = appendix.replace(" of NOTES.md", "").replace("NOTES.md", "the main text")
notes = notes.replace("[The application](application.md)", "Appendix II")
application = (submission / "application.md").read_text(encoding="utf-8").split("\n", 1)[1]
application = application.replace("[interval script](replay/sheared.py)", "interval script `sheared.py`")
application = application.replace("[recorded output](replay/sheared.txt)", "recorded output `sheared.txt`")
main = convert(notes)
diagram = (source / "gaps.tex").read_text(encoding="utf-8")
target = r"\textbf{Segment lemma.}"
assert main.count(target) == 1
main = main.replace(target, diagram + "\n" + target)
tex = (source / "header.tex").read_text(encoding="utf-8") + main
tex += "\n" + r"\vspace{5pt}\section{Appendix I. A second route to the rotation theorem}" + "\n"
tex += convert(appendix) + "\n" + r"\clearpage\section{Appendix II. A local drift law and a certified example}" + "\n"
tex += convert(application) + "\n" + r"\end{document}" + "\n"
tex = tex.replace("§", r"\S{}")
(output / "proof.tex").write_text(tex, encoding="utf-8")
subprocess.run(["tectonic", "--keep-logs", "proof.tex"], cwd=output, check=True)
shutil.copyfile(output / "proof.pdf", submission / "proof.pdf")
