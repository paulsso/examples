import re,os,sys,glob
d='/home/user/examples/cpp-game-engine/book/'
files=sorted(glob.glob(d+'[0-9][0-9]-*.md'))
def slug(h):
    s=h.strip().lower()
    s=re.sub(r'[^\w\- ]','',s)
    s=s.replace(' ','-')
    return s
anchors={}; heads={}
for f in files:
    b=os.path.basename(f); anchors[b]=set(); heads[b]={}
    incode=False
    for line in open(f):
        if line.startswith('```'): incode=not incode
        if incode: continue
        m=re.match(r'(#+) (.*)',line)
        if m:
            s=slug(m.group(2)); anchors[b].add(s); heads[b][s]=m.group(2).strip()
for f in files:
    b=os.path.basename(f); incode=False
    for i,line in enumerate(open(f),1):
        if line.startswith('```'): incode=not incode
        if incode: continue
        for m in re.finditer(r'\[([^\]]+)\]\(([^)#]*)(#([^)]*))?\)',line):
            txt,tf,an=m.group(1),m.group(2) or b,m.group(4)
            if tf not in anchors: print(b,i,'BADFILE',m.group(0)); continue
            if an and an not in anchors[tf]: print(b,i,'BADANCHOR',m.group(0)); continue
            # check text vs target
            mm=re.match(r'§(\d+)\.(\d+)(?:\.(\d+))?',txt)
            if mm and an:
                num=an.split('-')[0]
                want=''.join(x for x in mm.groups() if x)
                if num!=want: print(b,i,'MISMATCH',m.group(0))
                if int(mm.group(1))!=int(tf[:2]): print(b,i,'CHAPMISMATCH',m.group(0))
            mc=re.match(r'Chapter (\d+)',txt)
            if mc and int(mc.group(1))!=int(tf[:2]): print(b,i,'CHAPMISMATCH',m.group(0))
            if mc and an and not an.startswith(tf[:2].lstrip('0')): print(b,i,'CHAPANCHOR',m.group(0))
        # bare section refs
        stripped=re.sub(r'\[[^\]]*\]\([^)]*\)','',line)
        stripped=re.sub(r'`[^`]*`','',stripped)
        for m in re.finditer(r'§\s?\d+(\.\d+)*',stripped):
            ctx=stripped[max(0,m.start()-25):m.end()+5]
            if 'C book' in ctx or 'C book' in stripped: continue
            print(b,i,'BARE',m.group(0),'|',ctx.strip())
        for m in re.finditer(r'(?<!\[)\bChapter \d+',stripped):
            ctx=stripped[max(0,m.start()-25):m.end()+5]
            if 'C book' in ctx: continue
            print(b,i,'BARECH',m.group(0),'|',ctx.strip())
