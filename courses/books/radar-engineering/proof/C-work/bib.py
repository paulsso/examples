import re,glob,os,collections
B=os.path.expanduser('~/Projects/examples-wt/books-radar/radar-engineering/book/')
files=sorted(glob.glob(B+'*.md'))
entries=[]
for f in files:
    txt=open(f).read()
    m=re.search(r'^## Further reading\n(.*)',txt,re.S|re.M)
    if not m: continue
    items=re.split(r'\n- ',('\n'+m.group(1)).strip('\n'))
    for it in items:
        it=' '.join(it.lstrip('- ').split())
        if not it: continue
        authors=re.split(r'\*|"|“',it,1)[0]
        authors=re.sub(r'\bet al\.?','',authors)
        sur=[]
        for name in re.split(r',|\band\b|&',authors):
            w=[x for x in name.split() if x not in('Jr.','Jr','II','III','IV','(eds.)','(ed.)')]
            if not w: continue
            last=w[-1].strip('.,;:()')
            if re.fullmatch(r"[A-Z][\w'’\-]+",last) and not re.fullmatch(r'[A-Z]\.?',last) and len(w)>=2: sur.append(last)
        yr=re.findall(r'\b(1[6-9]\d\d|20[0-3]\d)\b',it)
        entries.append((os.path.basename(f)[:2],sur,yr[-1] if yr else None,it[:90]))
# dedupe by first surname+year
seen={}
for ch,s,y,t in entries:
    k=(s[0] if s else None,y)
    seen.setdefault(k,(ch,s,y,t))
E=list(seen.values())
firsts=[e[1][0] for e in E if e[1]]
unique={s for s in firsts if firsts.count(s)==1}
print("BIB entries:",len(E))
for e in sorted(E,key=lambda e:(e[1][0] if e[1] else '')): print('  ',e[0],e[1],e[2],'|',e[3][:70])
print("\nUNIQUE surnames autocited on bare mention:",sorted(s for s in unique if len(s)>=4))
def prose(f):
    out=[];inc=False
    for i,l in enumerate(open(f),1):
        if l.startswith('```'): inc=not inc; continue
        if inc or l.startswith('#') or l.startswith('    '): continue
        if l.startswith('## Further reading'): break
        l=re.sub(r'`[^`]*`','',l)
        out.append((i,l))
    return out
print("\nYEAR MENTIONS without matching (surname,year) entry:")
for f in files:
    for i,l in prose(f):
        for m in re.finditer(r'\b(1[6-9]\d\d|20[0-3]\d)\b',l):
            y=m.group(1); ctx=l[max(0,m.start()-90):m.end()+1]
            ok=any(y==e[2] and e[1] and re.search(r'\b%s\b'%re.escape(e[1][0]),ctx) for e in E)
            if not ok and re.search(r'[A-Z][a-z]+',ctx[-40:]):
                print(os.path.basename(f)[:2],i,repr(ctx[-80:]))
print("\nFIRST bare mention per chapter of each unique surname (check it is that work):")
for f in files:
    P=prose(f)
    for s in sorted(u for u in unique if len(u)>=4):
        for i,l in P:
            m=re.search(r'\b%s\b'%re.escape(s),l)
            if m:
                e=[x for x in E if x[1] and x[1][0]==s][0]
                print(os.path.basename(f)[:2],i,s,e[2],'|',repr(l[max(0,m.start()-50):m.end()+40]))
                break
