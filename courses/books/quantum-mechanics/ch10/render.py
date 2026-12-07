"""Render draft.md -> 10-hydrogen.md: fill program outputs, link sections and chapters."""
import re, sys
from pathlib import Path
BOOK = Path.home() / "Projects/examples-wt/books/quantum-mechanics/book"
HERE = Path(__file__).parent
_DROP = re.compile(r"[^\w\- ]", re.UNICODE)
slug = lambda t: _DROP.sub("", t.strip().lower()).replace(" ", "-")

s = (HERE / "draft.md").read_text()
out = (HERE / "out.txt").read_text()

def block(num):
    m = re.search(rf"^--- Example {re.escape(num)}:.*?(?=\n\n)", out, re.M | re.S)
    assert m, num
    return "```text\n" + m.group(0) + "\n```"
s = re.sub(r"\{\{OUT ([0-9.]+)\}\}", lambda m: block(m.group(1)), s)

# section anchors of this chapter
anchors = {}
for m in re.finditer(r"^#{2,3} (10\.[0-9.]+) (.+)$", s, re.M):
    anchors[m.group(1)] = slug(m.group(1) + " " + m.group(2))

def protect(text, fn):
    parts = re.split(r"(^```.*?^```$)", text, flags=re.M | re.S)
    return "".join(p if i % 2 else fn(p) for i, p in enumerate(parts))

def link_sections(t):
    return re.sub(r"\bSection (10(?:\.[0-9]+)+)\b", lambda m: f"[§{m.group(1)}](#{anchors[m.group(1)]})", t)

chap_files = {int(p.name[:2]): p.name for p in BOOK.glob("[0-9][0-9]-*.md")}
def link_chapters(t):
    lines = t.split("\n")
    res = []
    for line in lines:
        if line.startswith("#"):
            res.append(line); continue
        # drop existing chapter links, then relink
        line = re.sub(r"\[Chapter (\d+)\]\([0-9]{2}-[^)]*\.md\)", r"Chapter \1", line)
        def f(m):
            n = int(m.group(1))
            if n != 10 and n in chap_files:
                return f"[Chapter {n}]({chap_files[n]})"
            return m.group(0)
        line = re.sub(r"(?<!\[)\bChapter (\d+)\b(?! —)", f, line)
        res.append(line)
    return "\n".join(res)

s = protect(s, link_sections)
s = protect(s, link_chapters)
(BOOK / "10-hydrogen.md").write_text(s)
print("linked chapters:", sorted(k for k in chap_files if k != 10))
