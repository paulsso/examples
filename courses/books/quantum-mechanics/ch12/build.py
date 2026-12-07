import re, sys
out = open('out.txt').read()
blocks = {}
for m in re.finditer(r'^--- Example (12\.\d+):.*?(?=\n\n|\Z)', out, re.M | re.S):
    blocks[m.group(1)] = m.group(0)
src = ''.join(open(f'part{i}.md').read() for i in (1, 2, 3, 4))
def rep(m):
    return '```text\n' + blocks[m.group(1)] + '\n```'
res, n = re.subn(r'^@@OUT (12\.\d+)@@$', rep, src, flags=re.M)
print('replaced', n, 'of', len(blocks), file=sys.stderr)
open(sys.argv[1], 'w').write(res)
