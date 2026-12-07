import re, sys
out = open('out.txt').read()
blocks = {}
for m in re.finditer(r'^--- Example (\d+\.\d+): .*?(?=\n\n|\Z)', out, re.S | re.M):
    blocks[m.group(1)] = m.group(0).rstrip()
text = ''.join(open(f'part{i}.md').read() for i in (1, 2, 3, 4))
def sub(m):
    return '```text\n' + blocks[m.group(1)] + '\n```'
text = re.sub(r'^<<OUT (\d+\.\d+)>>$', sub, text, flags=re.M)
assert '<<OUT' not in text
open('/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics/book/02-euclidean-lattice.md', 'w').write(text)
open('draft.md', 'w').write(text)
