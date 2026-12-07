import re,glob,os
B=os.path.expanduser('~/Projects/examples-wt/books-qfd/quantum-field-dynamics/book')
entries=[]
for f in sorted(glob.glob(B+'/*.md')):
    t=open(f).read()
    if '## Further reading' in t:
        for l in t.split('## Further reading')[1].splitlines():
            if l.startswith('- '):
                authors=re.split(r'\*',l[2:],1)[0]
                names=[n.strip().split()[-1] for n in re.split(r',|\band\b',authors) if n.strip() and not n.strip().startswith('(')]
                y=re.findall(r'(1[6-9]\d\d|20[0-3]\d)',l)
                entries.append((names[0] if names else '', y[-1] if y else ''))
ents=set(entries); first=[e[0] for e in entries]
print(len(ents),'entries')
for f in sorted(glob.glob(B+'/*.md')):
    for i,l in enumerate(open(f),1):
        if l.startswith('- ') : continue
        for m in re.finditer(r"([A-Z][a-zü'’\-]+)(?:[^.;()]{0,60}?)\(?((?:1[6-9]|20)\d\d)\)?",l):
            name,y=m.group(1),m.group(2)
            if name in first and (name,y) not in ents:
                print(os.path.basename(f),i,name,y,'| entries for',name,[e for e in ents if e[0]==name])
