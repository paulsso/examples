"""Assemble the chapter from part*.md, replacing @@OUT 7.j@@ with the program output block."""
import re, sys, glob
out = open('out.txt').read()
blocks = {}
for m in re.finditer(r"^--- Example (7\.\d+): .*?(?=^\n|^--- |\Z)", out, re.S | re.M):
    blocks[m.group(1)] = m.group(0).rstrip("\n")
text = "".join(open(p).read() for p in sorted(glob.glob('part*.md')))
def sub(m):
    return "```text\n" + blocks[m.group(1)] + "\n```"
text, n = re.subn(r"@@OUT (7\.\d+)@@", sub, text)
dest = sys.argv[1]
open(dest, 'w').write(text)
words = len(re.findall(r"\w+", re.sub(r"</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?>", " ", text)))
print(f"{n} blocks substituted; {words} words -> {dest}")
