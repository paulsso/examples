import re,glob,os,sys
os.chdir(sys.argv[1])
def slug(h):
    s=h.strip().lower()
    s=re.sub(r'[^\w\- ]','',s)
    return s.replace(' ','-')
anchors={}
for f in sorted(glob.glob('*.md')):
    hs={}
    for line in open(f):
        m=re.match(r'(#+) (.*)',line)
        if m: hs[slug(m.group(2))]=m.group(2).strip()
    anchors[f]=hs
for f in sorted(glob.glob('*.md')):
    for n,line in enumerate(open(f),1):
        for m in re.finditer(r'\[([^\]]+)\]\(([^)#]*\.md)?(#[^)]*)?\)',line):
            text,tf,anc=m.groups()
            tf=tf or f
            if tf not in anchors: print(f,n,'MISSING FILE',tf);continue
            if anc:
                a=anc[1:]
                if a not in anchors[tf]: print(f,n,'BAD ANCHOR',text,tf,anc);continue
                head=anchors[tf][a]
                # compare numbers
                tn=re.search(r'(\d+(?:\.\d+)*)',text)
                hn=re.match(r'(?:Chapter )?(\d+(?:\.\d+)*)',head)
                chap=int(tf[:2])
                ok=True
                if tn and hn:
                    t=tn.group(1); h=hn.group(1)
                    if text.startswith('Chapter'):
                        ok = t.split('.')[0]==str(chap)
                    else:
                        ok = (t==h)
                print(('' if ok else 'MISMATCH '),f,n,repr(text),'->',tf,head)
            else:
                print('  ',f,n,repr(text),'->',tf,'(no anchor)')
