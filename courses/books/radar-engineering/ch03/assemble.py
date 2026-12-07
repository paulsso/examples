import re, sys
out = open('/home/oskar/scratch/qc/books/radar-engineering/ch03/out.txt').read()
blocks = {}
for m in re.finditer(r'^--- Example (3\.\d+): .*?(?=^\n--- |\Z)', out, re.M | re.S):
    blocks[m.group(1)] = m.group(0).rstrip('\n')
text = '\n\n'.join(open(f'/home/oskar/scratch/qc/books/radar-engineering/ch03/part{i}.md').read().strip('\n') for i in (1,2,3,4)) + '\n'
def rep(m):
    return '```text\n' + blocks[m.group(1)] + '\n```'
text = re.sub(r'^@@OUT (3\.\d+)@@$', rep, text, flags=re.M)
open('/home/oskar/Projects/examples-wt/books-radar/radar-engineering/book/03-radar-cross-section.md','w').write(text)
