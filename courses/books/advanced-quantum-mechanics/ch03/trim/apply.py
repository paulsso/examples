"""Apply (old, new) replacement pairs from a file to the chapter. Usage: apply.py pairs.py"""
import sys, re
path = '/home/oskar/Projects/examples-wt/books-aqm/advanced-quantum-mechanics/book/03-clebsch-gordan.md'
ns = {}
exec(open(sys.argv[1]).read(), ns)
s = open(path).read()
bad = 0
for a, b in ns['R']:
    if s.count(a) != 1:
        print('NOT FOUND/UNIQUE:', repr(a[:80]), s.count(a)); bad += 1; continue
    s = s.replace(a, b)
if not bad:
    open(path, 'w').write(s)
t = re.sub(r'</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?>', ' ', s)
print('words', len(re.findall(r'\w+', t)), 'bad', bad)
