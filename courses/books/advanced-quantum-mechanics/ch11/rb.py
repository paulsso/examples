"""Replace the body under a heading (up to the next heading of any level) in the chapter."""
import re, sys
P = '/home/oskar/Projects/examples-wt/books-aqm/advanced-quantum-mechanics/book/11-quantum-information.md'
def replace_body(heading, body, nth=0):
    t = open(P).read()
    lines = t.split('\n')
    idxs = [i for i, l in enumerate(lines) if l == heading]
    assert idxs, heading
    i = idxs[nth]
    j = i + 1
    while j < len(lines) and not re.match(r'#{1,4} ', lines[j]):
        j += 1
    new = lines[:i + 1] + [''] + body.strip('\n').split('\n') + [''] + lines[j:]
    open(P, 'w').write('\n'.join(new))
def replace_opening(body):
    t = open(P).read()
    a = t.index('\n', 0) + 1
    b = t.index('\n## 11.1 ')
    open(P, 'w').write(t[:a] + '\n' + body.strip('\n') + '\n' + t[b:])
def sub(old, new):
    t = open(P).read()
    assert t.count(old) == 1, old[:80]
    open(P, 'w').write(t.replace(old, new))
def replace_ex(num, body):
    t = open(P).read()
    a = t.index(f'**Exercise 11.{num}.**')
    m = re.search(r'\n(\*\*Exercise 11\.\d+\.\*\*|#{1,4} )', t[a + 5:])
    b = a + 5 + m.start() + 1
    open(P, 'w').write(t[:a] + body.strip('\n') + '\n\n' + t[b:])
