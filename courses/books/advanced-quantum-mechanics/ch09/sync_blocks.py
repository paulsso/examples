"""Replace every ```text block of the chapter with the program's output for that example."""
import re, subprocess, sys
md, prog = sys.argv[1], sys.argv[2]
out = subprocess.run([sys.executable, prog], capture_output=True, text=True, cwd=prog.rsplit('/', 1)[0]).stdout
sections = {}
for chunk in out.split('\n--- ')[1:]:
    head = chunk.split('\n', 1)[0]
    m = re.match(r'Example (9\.\d+):', head)
    if m:
        sections[m.group(1)] = ('--- ' + chunk).rstrip('\n')
text = open(md).read()
def rep(m):
    num = re.match(r'--- Example (9\.\d+):', m.group(1)).group(1)
    return '```text\n' + sections[num] + '\n```'
text, n = re.subn(r'```text\n(--- Example 9\.\d+:.*?)\n```', rep, text, flags=re.S)
open(md, 'w').write(text)
print('replaced', n)
