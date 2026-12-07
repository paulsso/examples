"""Assemble part*.md into the chapter: substitute {{OUT 11.j}} with the program's
output block, and unlink chapter links whose target file does not exist yet."""
import re, sys
from pathlib import Path
here = Path(__file__).parent
book = Path.home() / "Projects/examples-wt/books-qft/quantum-field-theory/book"
out = (here / "ch11.out").read_text()
blocks = {}
for chunk in out.split("\n--- ")[1:]:
    chunk = "--- " + chunk
    m = re.match(r"--- Example (11\.\d+):", chunk)
    if not m:
        continue
    body = chunk.split("\n\n")[0].rstrip("\n")
    blocks[m.group(1)] = body
text = "".join((here / f"part{i}.md").read_text() for i in (1, 2, 3, 4))
def sub(m):
    return "```text\n" + blocks[m.group(1)] + "\n```"
text = re.sub(r"\{\{OUT (11\.\d+)\}\}", sub, text)
def link(m):
    label, target = m.group(1), m.group(2)
    f = target.split("#")[0]
    if f.endswith(".md") and not (book / f).exists():
        return label
    return m.group(0)
text = re.sub(r"\[([^\]]+)\]\(([^)\s]+)\)", link, text)
assert "{{" not in text
(book / "11-running-alpha.md").write_text(text)
(here / "11-running-alpha.md").write_text(text)
print("ok", len(text.split()))
