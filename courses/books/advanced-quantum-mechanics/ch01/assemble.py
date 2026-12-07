"""Assemble 01-density-operators.md from the parts and the program output."""
import re
import sys
from pathlib import Path

HERE = Path(__file__).parent
DEST = Path.home() / "Projects/examples-wt/books-aqm/advanced-quantum-mechanics/book/01-density-operators.md"
FILE = "01-density-operators.md"

text = "".join((HERE / f"part{i}.md").read_text() for i in range(1, 5))
out = (HERE / "out.txt").read_text().split("\n--- Exercise answers")[0]

blocks = {}
for chunk in out.split("\n--- Example ")[1:]:
    num = chunk.split(":")[0]
    blocks[num] = "```text\n--- Example " + chunk.rstrip("\n") + "\n```"


def sub_out(m):
    return blocks[m.group(1)]


text = re.sub(r"@@OUT ([\d.]+)@@", sub_out, text)
if "@@" in text:
    sys.exit("unsubstituted placeholder")


def slug(h):
    return re.sub(r"[^\w\- ]", "", h.strip().lower()).replace(" ", "-")


anchors = {}
for line in text.splitlines():
    m = re.match(r"(##+) (1\.\d(?:\.\d)?) (.*)", line)
    if m:
        anchors[m.group(2)] = slug(m.group(2) + " " + m.group(3))

# link § references to this chapter (not sister-book ones, which are preceded by "book, ")
def link_sec(m):
    num = m.group(1)
    return f"[§{num}]({FILE}#{anchors[num]})"


lines = text.split("\n")
res = []
in_code = False
for line in lines:
    if line.startswith("```"):
        in_code = not in_code
    if in_code or line.startswith("#") or line.startswith("    "):
        res.append(line)
        continue
    line = re.sub(r"(?<!book, )(?<!\[)§(1\.\d(?:\.\d)?)(?![\d])", link_sec, line)
    line = re.sub(r"(?<!\[)Sub chapter (1\.\d)(?![\d.])",
                  lambda m: f"[Sub chapter {m.group(1)}]({FILE}#{anchors[m.group(1)]})", line)
    res.append(line)
text = "\n".join(res)
DEST.write_text(text)
print("written", DEST, len(re.findall(r"\w+", re.sub(r"</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?>", " ", text))), "words")
