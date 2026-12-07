import re, sys
d = '/home/oskar/scratch/qc/books/radar-engineering/ch08/'
out = open(d + 'out.txt').read()
blocks = {}
for b in re.split(r'\n(?=--- Example )', out):
    if b.startswith('--- Example '):
        num = b.split(':')[0].split()[-1]
        blocks[num] = b.split('\n\n')[0].rstrip('\n')
t = open(d + 'ch08.tmpl.md').read()
def sub(m):
    return '```text\n' + blocks[m.group(1)] + '\n```'
t2 = re.sub(r'\{\{OUT:([0-9.]+)\}\}', sub, t)
assert '{{' not in t2
open('/home/oskar/Projects/examples-wt/books-radar/radar-engineering/book/08-doppler-processing.md', 'w').write(t2)
words = len(re.findall(r"\w+", re.sub(r"</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?>", " ", t2)))
print('words', words)
