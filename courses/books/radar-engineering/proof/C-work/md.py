import re,glob,os
B=os.path.expanduser('~/Projects/examples-wt/books-radar/radar-engineering/book/')
for f in sorted(glob.glob(B+'*.md')):
    inc=False; para=[]
    for i,l in enumerate(open(f),1):
        if l.startswith('```'): inc=not inc; continue
        if inc: continue
        if l.startswith('|'):
            for m in re.finditer(r'`[^`]*`',l):
                if '|' in m.group(0): print(os.path.basename(f),i,'PIPE-IN-CODE',m.group(0))
        if l.count('`')%2: print(os.path.basename(f),i,'ODD-BACKTICKS',l.strip()[:100])
        if re.search(r'\$[^$\s][^$]*\$',l): print(os.path.basename(f),i,'LATEX?',l.strip()[:100])
        if re.search(r'\b(\w+) \1\b',l) and not l.startswith('    '):
            m=re.search(r'\b(\w+) \1\b',l)
            if not m.group(1).isdigit(): print(os.path.basename(f),i,'REPEAT',m.group(0),'|',l.strip()[:90])
