import re
d='/home/oskar/scratch/qc/books/quantum-field-dynamics/ch12/'
out=open(d+'output.txt').read()
blocks={}
for chunk in out.split('\n\n'):
    chunk=chunk.strip('\n')
    m=re.match(r'--- Example (12\.\d+):', chunk)
    if m: blocks[m.group(1)]=chunk
s=''.join(open(d+p).read() for p in ('part1.md','part2.md','part3.md','part4.md'))
s2=re.sub(r'\{\{(12\.\d+)\}\}',lambda m:'```text\n'+blocks[m.group(1)]+'\n```',s)
print(len(blocks))
open('/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics/book/12-lattice-field-theory.md','w').write(s2)
