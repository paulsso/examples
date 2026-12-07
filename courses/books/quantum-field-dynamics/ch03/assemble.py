import re, sys
d = '/home/oskar/scratch/qc/books/quantum-field-dynamics/ch03/'
out = open(d + 'out.txt').read()
blocks = {}
for chunk in out.split('\n\n'):
    chunk = chunk.strip('\n')
    m = re.match(r'--- Example (3\.\d+):', chunk)
    if m:
        blocks[m.group(1)] = chunk.rstrip('\n')
src = ''.join(open(d + p).read() for p in ('part1.md', 'part2.md', 'part3.md', 'part4.md'))
used = set()
MP = {k: (k if k <= 17 else k - 1) for k in range(1, 28) if k != 18}
def sub(m):
    key = '3.%d' % MP[int(m.group(1).split('.')[1])]
    used.add(key)
    return '```text\n' + blocks[key] + '\n```'
res = re.sub(r'@@(3\.\d+)@@', sub, src)
missing = set(blocks) - used
print('unused blocks', missing, file=sys.stderr)
open('/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics/book/03-generating-functional.md', 'w').write(res)
