import re, glob, os
B = os.path.expanduser('~/Projects/examples-wt/books-qfd/quantum-field-dynamics/book')
for f in sorted(glob.glob(B + '/*.md')):
    n = os.path.basename(f)
    infence = False
    for i, line in enumerate(open(f), 1):
        if line.startswith('```'): infence = not infence; continue
        if infence or line.startswith('# '): continue
        # remove links
        s = re.sub(r'\[[^\]]*\]\([^)]*\)', 'LINK', line)
        for m in re.finditer(r'(Chapters? \d+(?:[–-]\d+)?|§\s?\d+(?:\.\d+)*|Sections? \d+\.\d+|Sub chapter \d+\.\d+)', s):
            ctx = s[max(0, m.start()-70):m.end()+10].replace('\n',' ')
            if re.search(r'book,? ?(its )?$|book,? (its )?(Chapter|§)', s[max(0,m.start()-25):m.start()+3]):
                continue
            print(f'{n}:{i}: {m.group(1)!r}  ...{ctx}')
