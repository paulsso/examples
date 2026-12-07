import re,sys,glob,os
files=sorted(glob.glob('[01]*.md'))
def slug(h):
    s=h.strip().lower()
    s=re.sub(r'[^\w\- ]','',s)
    return s.replace(' ','-')
anchors={}
for f in files:
    anchors[f]=set()
    for l in open(f):
        m=re.match(r'#+ (.*)',l)
        if m: anchors[f].add(slug(m.group(1)))
for f in sys.argv[1:]:
    for i,l in enumerate(open(f),1):
        for m in re.finditer(r'\[([^\]]*)\]\(([^)]*)\)',l):
            txt,tgt=m.groups()
            if tgt.startswith('http'): continue
            fn,_,anc=tgt.partition('#')
            fn=fn or f
            if fn not in anchors: print(f"{f}:{i}: missing file {tgt}"); continue
            if anc and anc not in anchors[fn]: print(f"{f}:{i}: missing anchor {tgt}")
            nums=re.findall(r'§(\d+(?:\.\d+)*)',txt)
            cm=re.match(r'Chapter (\d+)',txt)
            if cm and int(fn[:2])!=int(cm.group(1)): print(f"{f}:{i}: chapter mismatch {txt} -> {tgt}")
            if nums:
                n=nums[0].replace('.','')
                if anc and not anc.startswith(n+'-'): print(f"{f}:{i}: section mismatch {txt} -> {tgt}")
                if int(nums[0].split('.')[0])!=int(fn[:2]): print(f"{f}:{i}: file mismatch {txt} -> {tgt}")
