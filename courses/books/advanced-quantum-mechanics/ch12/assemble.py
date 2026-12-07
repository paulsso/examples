"""Assemble 12-dirac.md from the parts, pasting program output and linking § references."""
import re
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
out = (here / "out.txt").read_text()
text = "".join((here / f"part{i}.md").read_text() for i in (1, 2, 3, 4))

# output blocks: from '--- Example N: ...' to the line before the next blank line followed by '---' / end
blocks = {}
for m in re.finditer(r"^--- Example (12\.\d+): .*?(?=\n\n--- |\Z)", out, re.S | re.M):
    blocks[m.group(1)] = m.group(0).rstrip("\n")


def paste(m):
    key = m.group(1)
    return "```text\n" + blocks[key] + "\n```"


text = re.sub(r"<<OUT (12\.\d+)>>", paste, text)
assert "<<OUT" not in text

# heading slugs
def gh(t):
    return re.sub(r"[^\w\- ]", "", t.strip().lower()).replace(" ", "-")

slugs = {}
for m in re.finditer(r"^(##|###) (12\.\d(?:\.\d)?) (.*)$", text, re.M):
    slugs[m.group(2)] = gh(m.group(2) + " " + m.group(3))

lines = text.split("\n")
fence = False
for i, line in enumerate(lines):
    if line.startswith("```"):
        fence = not fence
        continue
    if fence or line.startswith("#"):
        continue
    line = re.sub(r"(?<!\[)§(12\.\d(?:\.\d)?)(?![\d.]*\])",
                  lambda m: f"[§{m.group(1)}](#{slugs[m.group(1)]})", line)
    line = re.sub(r"(?<!\[)Sub chapter (12\.\d)\b(?!\.\d)",
                  lambda m: f"[Sub chapter {m.group(1)}](#{slugs[m.group(1)]})", line)
    lines[i] = line
text = "\n".join(lines)

dest = Path(sys.argv[1])
dest.write_text(text)
print(f"wrote {dest}: {len(re.findall(r'[A-Za-z0-9_]+', text))} rough words")
