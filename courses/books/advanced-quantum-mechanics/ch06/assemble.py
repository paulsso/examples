"""Assemble the chapter: replace @@OUT N@@ lines by the program's output block for Example 6.N."""
import re, sys
out = open('out.txt').read()
blocks = {}
for m in re.finditer(r'^--- Example (6\.\d+):.*?(?=\n\n|\Z)', out, re.M | re.S):
    blocks[m.group(1)] = m.group(0)
parts = [open(p).read() for p in sys.argv[2:]]
text = ''.join(parts)
def sub(m):
    return '```text\n' + blocks[m.group(1)] + '\n```'
text = re.sub(r'^@@OUT (6\.\d+)@@$', sub, text, flags=re.M)
open(sys.argv[1], 'w').write(text)
W = len(re.findall(r'\w+', re.sub(r'</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?>', ' ', text)))
print('words', W)
