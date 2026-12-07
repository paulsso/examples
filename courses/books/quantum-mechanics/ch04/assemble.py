import re, sys
out = open('out.txt').read()
blocks = {}
for m in re.finditer(r'^--- Example (4\.\d+): .*?(?=\n\n|\Z)', out, re.M | re.S):
    blocks[m.group(1)] = m.group(0)
src = open(sys.argv[1]).read()
def rep(m):
    return "```text\n" + blocks[m.group(1)] + "\n```"
res = re.sub(r'^@@(4\.\d+)@@$', rep, src, flags=re.M)
assert '@@' not in res
open(sys.argv[2], 'w').write(res)
print(len(blocks), "blocks")
