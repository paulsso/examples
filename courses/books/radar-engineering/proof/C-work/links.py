import re,glob,os,sys
B=os.path.expanduser('~/Projects/examples-wt/books-radar/radar-engineering/book/')
files=sorted(glob.glob(B+'*.md'))
def slug(h):
    s=h.strip().lower()
    s=re.sub(r'[^\w\- ]','',s)
    return s.replace(' ','-')
anchors={}
for f in files:
    fn=os.path.basename(f); anchors[fn]={}
    for line in open(f):
        m=re.match(r'^(#+) (.*)',line)
        if m:
            h=m.group(2); a=slug(h)
            num=re.match(r'(Chapter )?(\d+(\.\d+)*)',h)
            anchors[fn][a]=h
chap={os.path.basename(f):os.path.basename(f)[:2] for f in files}
for f in files:
    fn=os.path.basename(f)
    txt=open(f).read()
    lines=txt.split('\n')
    incode=False
    for i,line in enumerate(lines,1):
        if line.startswith('```'): incode=not incode; continue
        if incode: continue
        for m in re.finditer(r'\[([^\]]*)\]\(([^)#]*)(#[^)]*)?\)',line):
            text,target,anc=m.group(1),m.group(2),m.group(3)
            tf=target or fn
            if tf not in anchors: print(fn,i,'BADFILE',m.group(0)); continue
            if anc:
                a=anc[1:]
                if a not in anchors[tf]: print(fn,i,'BADANCHOR',m.group(0)); continue
                h=anchors[tf][a]
            else: h=None
            mm=re.search(r'§(\d+(\.\d+)*)',text)
            if mm:
                num=mm.group(1)
                if h is None: print(fn,i,'NOANCHOR §',m.group(0)); continue
                hn=re.match(r'(\d+(\.\d+)*)',h)
                if not hn or hn.group(1)!=num: print(fn,i,'MISMATCH',text,'->',h)
            mc=re.search(r'Chapter (\d+)',text)
            if mc:
                if int(mc.group(1))!=int(tf[:2]): print(fn,i,'CHAPMISMATCH',m.group(0))
        # bare refs
        stripped=re.sub(r'\[[^\]]*\]\([^)]*\)','',line)
        stripped=re.sub(r'`[^`]*`','',stripped)
        for mm in re.finditer(r'(§\s?\d+(\.\d+)*|Section \d+\.\d+|[Cc]hapters? \d+)',stripped):
            ctx=stripped[max(0,mm.start()-40):mm.end()+5]
            if re.search(r'(python-audio|computational-physics|quantum|THEORY|\bits |book,|course,)',ctx): continue
            print(fn,i,'BARE',repr(ctx))
