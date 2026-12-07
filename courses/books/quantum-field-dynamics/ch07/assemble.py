import re, sys
out = open('/tmp/ch07.out').read().split('\n--- Exercise answers')[0]
blocks = {}
for chunk in out.split('\n--- Example ')[1:]:
    num = chunk.split(':')[0]
    blocks[num] = ('--- Example ' + chunk).rstrip('\n')
text = ''.join(open(f).read() for f in ['part1.md','part2.md','part3.md','part4.md'])
def sub(m):
    return blocks[m.group(1)]
text = re.sub(r'@@([0-9.]+)@@', sub, text)
open(sys.argv[1],'w').write(text)
print(len(re.findall(r"\w+", re.sub(r"</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?>", " ", text))))
