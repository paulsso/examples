"""Assemble the chapter from part*.md and fill every ```text block with the program's output."""
import re, sys
out = open(sys.argv[1]).read()
blocks = {}
for chunk in re.split(r'\n(?=--- )', out):
    m = re.match(r'--- Example (12\.\d+):', chunk)
    if m:
        blocks[m.group(1)] = chunk.strip('\n')
text = ''.join(open(f'part{i}.md').read() for i in range(1, 5))
def repl(m):
    num = re.match(r'--- Example (12\.\d+):', m.group(1)).group(1)
    return '```text\n' + blocks[num] + '\n```'
text, n = re.subn(r'```text\n(--- Example 12\.\d+:[^\n]*)\n.*?```', repl, text, flags=re.S)
print('filled', n, file=sys.stderr)
open(sys.argv[2], 'w').write(text)
