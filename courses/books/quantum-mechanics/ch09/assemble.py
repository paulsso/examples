import re, sys
out = open('out.txt').read().split('\n--- Exercise answers')[0]
blocks = {}
for m in re.finditer(r'^--- Example (9\.\d+):.*?(?=\n\n--- |\Z)', out, re.S | re.M):
    blocks[m.group(1)] = m.group(0).rstrip('\n')
src = open('condensed.md').read()
def rep(m):
    return '```text\n' + blocks[m.group(1)] + '\n```'
res = re.sub(r'@@OUT (9\.\d+)@@', rep, src)
assert '@@OUT' not in res
open(sys.argv[1], 'w').write(res)
print(len(blocks))
