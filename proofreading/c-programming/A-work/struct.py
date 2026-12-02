import re,sys,glob
for f in sorted(glob.glob('[01][0-9]-*.md'))[1:]:
    subs={}; secs={}; cur=None
    for line in open(f):
        m=re.match(r'^## (\d+)\.(\d+) ',line)
        if m: subs[m.group(2)]=0; cs=m.group(2)
        m=re.match(r'^### (\d+\.\d+\.\d+) ',line)
        if m: cur=m.group(1); secs[cur]=0; subs[cs]+=1
        if re.match(r'^\*\*Exercise \d+\.\d+\.\*\*',line) and cur: secs[cur]+=1
    print(f, 'subs',len(subs), 'secs/sub',list(subs.values()), 'ex/sec', sorted(set(secs.values())))
