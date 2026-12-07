"""Assemble the chapter from part*.md, replacing @@OUT N.j@@ with the program's output block."""
import re, sys, pathlib
d = pathlib.Path(__file__).parent
out = (d / "out.txt").read_text()
blocks = {}
for m in re.finditer(r"^--- Example (\d+\.\d+): .*?(?=\n\n--- |\n\nChapter \d+ examples|\Z)", out, re.S | re.M):
    blocks[m.group(1)] = m.group(0).rstrip("\n")
parts = sorted(d.glob("part*.md"))
text = "".join(p.read_text() for p in parts)
def sub(m):
    k = m.group(1)
    return "```text\n" + blocks[k] + "\n```"
text = re.sub(r"^@@OUT (\d+\.\d+)@@$", sub, text, flags=re.M)
dest = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else d / "chapter.md"
dest.write_text(text)
words = len(re.findall(r"\w+", re.sub(r"</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?>", " ", text)))
print(dest, words, "words; placeholders left:", text.count("@@OUT"))
