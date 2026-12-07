import re, sys
d = '/home/oskar/scratch/qc/books/advanced-quantum-mechanics/ch10/'
out = open(d + 'out.txt').read().split('\n--- Exercise answers')[0]
blocks = {}
for b in re.split(r'\n(?=--- Example)', out):
    m = re.match(r'--- Example (\S+):', b)
    if m:
        blocks[m.group(1)] = b.strip('\n')
text = ''.join(open(d + f'part{i}.md').read() for i in (1, 2, 3, 4))
def sub(m):
    return blocks[m.group(1)]
text, n = re.subn(r'@@(\S+?)@@', sub, text)
print('substituted', n, file=sys.stderr)
open('/home/oskar/Projects/examples-wt/books-aqm/advanced-quantum-mechanics/book/10-open-systems.md', 'w').write(text)
