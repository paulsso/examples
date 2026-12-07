import re, sys
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qfd/site')
from ssg.slug import github_slug
B = '/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics/book/'
import os
files = {int(f[:2]): f for f in os.listdir(B) if re.match(r'\d\d-.*\.md$', f)}
def sec(num):
    ch = int(num.split('.')[0])
    f = files[ch]
    for line in open(B + f):
        m = re.match(r'#+ (' + re.escape(num) + r' .*)', line.strip())
        if m:
            return f + '#' + github_slug(m.group(1))
    raise KeyError(num)
def own(num):
    for p in ('part1.md','part2.md','part3.md','part4.md'):
        for line in open(p):
            m = re.match(r'#+ (' + re.escape(num) + r' .*)', line.strip())
            if m: return '#' + github_slug(m.group(1))
    raise KeyError(num)
specific = [
 ("The bridge of Chapter 2 is now literal", f"The bridge of [Chapter 2]({sec('2.3')}) is now literal"),
 ("the lattice mass `m̂` of Chapter 2", f"the lattice mass `m̂` of [§2.3.3]({sec('2.3.3')})"),
 ("In Chapter 4 ultraviolet divergences", f"In [Chapter 4]({sec('4.2')}) ultraviolet divergences"),
 ("The momentum cutoffs of Chapter 4 broke", f"The momentum cutoffs of [§4.4]({sec('4.4')}) broke"),
 ("the counterterms of Chapter 5", f"the counterterms of [§5.1.2]({sec('5.1.2')})"),
 ("As in Chapter 9, comparing", f"As in [§9.1]({sec('9.1')}), comparing"),
 ("the continuum of Chapter 9 where Faddeev", f"the continuum of [§9.2]({sec('9.2')}) where Faddeev"),
 ("with no Gribov copies", f"with no Gribov copies ([§9.4.2]({sec('9.4.2')}))"),
 ("(the construction of Chapter 2 and", f"(the construction of [§2.4.1]({sec('2.4.1')}) and"),
 ("Wilson's blocking in Chapter 6", f"Wilson's blocking in [§6.3]({sec('6.3')})"),
 ("dimensional transmutation (Chapter 10)", f"dimensional transmutation ([§10.4]({sec('10.4')}))"),
 ("the triviality met in Chapters 5 and 6", f"the triviality met in Chapters [5]({files[5]}) and [6]({files[6]})"),
 ("(Chapter 8 and the quantum", f"([§8.4]({sec('8.4')}) and the quantum"),
 ("on the gauge fields (Chapter 1)", f"on the gauge fields ([§1.4]({sec('1.4')}))"),
]
for p in ('part1.md','part2.md','part3.md','part4.md'):
    s = open(p).read()
    for a, b in specific:
        if a in s:
            s = s.replace(a, b, 1)
    # Section 12.x.y -> own anchors
    s = re.sub(r'Section (12\.\d(?:\.\d)?)', lambda m: f'[§{m.group(1)}]({own(m.group(1))})', s)
    # remaining plain "Chapter N" for existing files (not 11, 12), not already in [..]
    def gen(m):
        n = int(m.group(1))
        if n in files and n != 12:
            return f'[Chapter {n}]({files[n]})'
        return m.group(0)
    lines = s.split('\n')
    out = []; fence = False
    for line in lines:
        if line.startswith('```'): fence = not fence
        if not fence and not line.startswith('#'):
            line = re.sub(r'(?<!\[)(?<!book\'s )(?<!book, )Chapter (\d+)\b(?!\])', gen, line)
        out.append(line)
    open(p, 'w').write('\n'.join(out))
