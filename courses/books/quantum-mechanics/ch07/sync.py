"""Replace each ```text block in the chapter with the program's output for that example."""
import re, subprocess, sys
md='/home/oskar/Projects/examples-wt/books/quantum-mechanics/book/07-two-level-systems.md'
out=subprocess.run([sys.executable,'-B','/home/oskar/Projects/examples-wt/books/quantum-mechanics/book/examples/ch07.py'],capture_output=True,text=True).stdout
secs={}
for chunk in out.split('\n--- ')[1:]:
    head=chunk.split('\n',1)[0]
    m=re.match(r'Example (\S+):',head)
    if m: secs[m.group(1)]='--- '+chunk.rstrip('\n')
t=open(md).read()
def rep(m):
    body=m.group(1); n=re.match(r'--- Example (\S+):',body).group(1)
    return '```text\n'+secs[n].split('\n\nChapter 7 examples')[0].split('\n\n--- Exercise')[0]+'\n```'
t2=re.sub(r'```text\n(.*?)\n```',rep,t,flags=re.S)
open(md,'w').write(t2); print('changed' if t2!=t else 'same')
