import re, sys
f = sys.argv[1]; chap = sys.argv[2]
s = open(f).read()
def slug(h):
    t = h.strip().lower()
    t = re.sub(r'[^\w\- ]', '', t)
    return t.replace(' ', '-')
anchors = {}
for m in re.finditer(r'^(#{2,3}) ((\d+(?:\.\d+)+) .*)$', s, re.M):
    anchors[m.group(3)] = slug(m.group(2))
out=[]; code=False; n=0
for line in s.split('\n'):
    if line.startswith('```'): code = not code
    if not code and not line.startswith('    '):
        def r(m):
            global n
            num = m.group(2)
            if not num.startswith(chap + '.') or num not in anchors:
                return m.group(0)
            n += 1
            return f'{m.group(1)}[§{num}](#{anchors[num]})'
        line = re.sub(r'(^|[^\[\w])(?:Section|Sub chapter) (\d+(?:\.\d+)+)', r, line)
    out.append(line)
open(f,'w').write('\n'.join(out))
print(f, n, 'replaced')
