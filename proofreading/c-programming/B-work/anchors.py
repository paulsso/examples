import re,os,sys,glob
D='/home/user/examples/c-programming/book'
files=sorted(glob.glob(D+'/*.md'))
heads={}
def slug(t):
    t=t.strip().lower()
    t=re.sub(r'[^\w\- ]','',t)
    return t.replace(' ','-')
for f in files:
    b=os.path.basename(f); heads[b]={}
    for line in open(f):
        m=re.match(r'^(#+) (.*)',line)
        if m: heads[b][slug(m.group(2))]=m.group(2).strip()
for f in files:
    b=os.path.basename(f)
    for i,line in enumerate(open(f),1):
        for m in re.finditer(r'\[([^\]]*)\]\(([^)#]*)(?:#([^)]*))?\)',line):
            txt,tf,anc=m.groups()
            tf=tf or b
            if tf not in heads: print('NOFILE',b,i,m.group(0)); continue
            if anc and anc not in heads[tf]: print('NOANCHOR',b,i,m.group(0)); continue
            # compare section number in text to anchor
            tm=re.search(r'§(\d+(?:\.\d+)*)',txt); cm=re.search(r'Chapter (\d+)',txt)
            if anc:
                h=heads[tf][anc]; hn=re.match(r'(\d+(?:\.\d+)*)',h)
                hn=hn.group(1) if hn else ''
                if tm and tm.group(1)!=hn: print('MISMATCH',b,i,txt,'->',h)
                if cm and not hn.startswith(cm.group(1)+'.') and hn!=cm.group(1): 
                    if not h.startswith('Chapter '+cm.group(1)): print('CHMISMATCH',b,i,txt,'->',h)
            elif cm:
                ch=int(cm.group(1)); 
                if not tf.startswith('%02d'%ch): print('CHFILE',b,i,txt,tf)
            print('LINK',b,i,txt,'->',tf,anc,'=>',heads[tf].get(anc,'') if anc else '', file=open('links.txt','a'))
