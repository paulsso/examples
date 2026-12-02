import re,glob,os,sys
os.chdir('/home/user/examples/cpp-game-engine/book')
files=sorted(glob.glob('*.md'))
# build anchors
def slug(h):
    s=h.strip().lower()
    s=re.sub(r'[^\w\- ]','',s)
    return s.replace(' ','-')
anchors={}
for f in files:
    A=set()
    for line in open(f):
        m=re.match(r'^(#+)\s+(.*)',line)
        if m: A.add(slug(m.group(2)))
    anchors[f]=A
for f in files:
    txt=open(f).read()
    # join lines for link detection
    t=txt
    for m in re.finditer(r'\[([^\]]+)\]\(([^)#]*)(#[^)]*)?\)',t,re.S):
        text=m.group(1).replace('\n',' ');tgt=m.group(2) or f;anc=(m.group(3) or '')[1:]
        line=t[:m.start()].count('\n')+1
        if tgt not in anchors: print(f,line,'BADFILE',tgt);continue
        if anc and anc not in anchors[tgt]: print(f,line,'BADANCHOR',anc)
        sm=re.search(r'§(\d+)\.(\d+)(?:\.(\d+))?',text)
        cm=re.search(r'Chapter (\d+)',text)
        fn=int(tgt[:2])
        if sm:
            n=''.join(x for x in sm.groups() if x)
            if int(sm.group(1))!=fn or not anc.startswith(n): print(f,line,'MISMATCH',text,tgt,anc)
        elif cm:
            if int(cm.group(1))!=fn: print(f,line,'CHMISMATCH',text,tgt)
    # bare §
    for i,l in enumerate(txt.split('\n'),1):
        for mm in re.finditer(r'§\d+(\.\d+)*',l):
            pre=l[:mm.start()]
            if pre.endswith('[') : continue
            if 'C book' in l: continue
            print(f,i,'BARE?',l.strip()[:120])
