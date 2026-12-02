import re,glob,sys
for f in sorted(glob.glob('*.md')):
    txt=open(f).read()
    lines=txt.split('\n')
    infence=False
    para=[];start=0
    for n,l in enumerate(lines,1):
        if l.startswith('```'):
            infence=not infence; continue
        if infence: continue
        # doubled words
        for m in re.finditer(r'\b(\w+)\s+\1\b',l,re.I):
            if m.group(1).lower() not in ('that','had'): print(f,n,'DOUBLE',m.group(0))
        if l.strip()=='' :
            p=' '.join(para)
            # strip indented code
            if p.count('`')%2: print(f,start,'ODD BACKTICKS',p[:80])
            para=[];continue
        if not para: start=n
        if not l.startswith('    '): para.append(l)
    # cross-line doubles
    flat=re.sub(r'```.*?```','',txt,flags=re.S)
    for m in re.finditer(r'\b(\w+)\n\s*\1\b',flat):
        print(f,'XLINE DOUBLE',repr(m.group(0)))
