import re, sys
out = open('/tmp/ch08.out').read()
blocks = {}
for chunk in out.split('\n--- Example ')[1:]:
    lines = ('--- Example ' + chunk).split('\n')
    body = []
    for l in lines:
        if l.strip() == '': break
        body.append(l)
    num = lines[0].split(':')[0].replace('--- Example ', '')
    blocks[num] = '\n'.join(body)
for p in sys.argv[1:]:
    s = open(p).read()
    def rep(m):
        first = m.group(1).split('\n')[0]
        num = first.split(':')[0].replace('--- Example ', '')
        return '```text\n' + blocks[num] + '\n```'
    s2 = re.sub(r'```text\n(.*?)\n```', rep, s, flags=re.S)
    if s2 != s: print('updated', p)
    open(p, 'w').write(s2)
