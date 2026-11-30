"""Wrap every cell of the rows between {\color{blue} and } in \textcolor{blue}{...} (a group cannot span &)."""
import sys
p = sys.argv[1]
lines = open(p, encoding="utf-8").read().split("\n")
out, inblock = [], False
for l in lines:
    if l.strip() == "{\color{blue}":
        inblock = True; continue
    if inblock and l.strip() == "}":
        inblock = False; continue
    if inblock and l.strip().endswith("\\\\"):
        cells = l.strip()[:-2].split(" & ")
        l = " & ".join("\textcolor{blue}{" + c.strip() + "}" for c in cells) + " \\\\"
    out.append(l)
open(p, "w", encoding="utf-8", newline="\n").write("\n".join(out))
