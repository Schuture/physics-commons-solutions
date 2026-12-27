from pathlib import Path

p = Path("NOTES.md")
s = p.read_text()
t = Path("../.tmp/spectable").read_text().strip()
i = "<!-- spectral-summary -->"
j = "<!-- spectral-summary-end -->"
assert t.startswith(i) and t.endswith(j)
p.write_text(s[: s.index(i)] + t + s[s.index(j) + len(j) :])
