import re, sys
d = '/home/oskar/scratch/qc/books/quantum-field-theory/ch10/'
out = open('/tmp/ch10out.txt').read()
blocks = {}
for chunk in out.split('\n\n--- ')[1:]:
    chunk = '--- ' + chunk
    m = re.match(r'--- Example (10\.\d+):', chunk)
    if m:
        blocks[m.group(1)] = chunk.rstrip('\n')
text = ''.join(open(d + f'part{i}.md').read() for i in (1, 2, 3, 4))
def sub(m):
    return '```text\n' + blocks[m.group(1)] + '\n```'
text, n = re.subn(r'@@OUT (10\.\d+)@@', sub, text)
print('substituted', n, file=sys.stderr)
open('/home/oskar/Projects/examples-wt/books-qft/quantum-field-theory/book/10-compton-mott-bhabha.md', 'w').write(text)
open(d + '10-compton-mott-bhabha.md', 'w').write(text)
