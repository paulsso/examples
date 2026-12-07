import re, sys
out = open('/tmp/o5.txt').read()
sections = {}
for chunk in out.split('\n\n'):
    chunk = chunk.strip('\n')
    m = re.match(r'--- Example (5\.\d+):', chunk)
    if m:
        sections[m.group(1)] = chunk
md = ''.join(open(f'part{i}b.md').read() for i in range(1, 5))
def repl(m):
    body = m.group(1)
    num = re.match(r'--- Example (5\.\d+):', body).group(1)
    if body.strip('\n') != sections[num]:
        print('updated block', num, file=sys.stderr)
    return '```text\n' + sections[num] + '\n```'
md = re.sub(r'```text\n(.*?)\n```', repl, md, flags=re.S)
open('05-feynman-diagrams.md', 'w').write(md)
