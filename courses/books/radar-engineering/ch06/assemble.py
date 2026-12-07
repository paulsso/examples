import re, sys
out = open('out.txt').read()
blocks = {}
for m in re.finditer(r'^--- Example (\S+): .*?(?=\n\n|\Z)', out, re.S | re.M):
    blocks[m.group(1)] = m.group(0)
text = '\n\n'.join(open(f'part{i}.md').read().strip('\n') for i in range(1, 5)) + '\n'
def sub(m):
    return '```text\n' + blocks[m.group(1)] + '\n```'
text, n = re.subn(r'^@@OUT (\S+)@@$', sub, text, flags=re.M)
print('substituted', n, file=sys.stderr)
open('/home/oskar/Projects/examples-wt/books-radar/radar-engineering/book/06-pulse-compression.md', 'w').write(text)
