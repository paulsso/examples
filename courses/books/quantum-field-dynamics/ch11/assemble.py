import re, sys
out = open('out.txt').read()
blocks = {}
for m in re.finditer(r"\n--- Example (\S+): .*?(?=\n\n--- |\n\nChapter|\Z)", out, re.S):
    blocks[m.group(1)] = m.group(0).strip("\n")
parts = [open(p).read() for p in sys.argv[2:]]
text = "".join(parts)
def rep(m):
    return "```text\n" + blocks[m.group(1)] + "\n```"
text = re.sub(r"@@OUT (\S+)@@", rep, text)
open(sys.argv[1], 'w').write(text)
print(len(re.findall(r"\w+", re.sub(r"</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?>", " ", text))))
