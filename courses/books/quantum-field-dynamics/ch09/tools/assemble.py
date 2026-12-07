import re, unicodedata, sys
D = '/home/oskar/scratch/qc/books/quantum-field-dynamics/ch09/'
text = ''.join(open(D + f'part{i}.md').read() for i in (1, 2, 3, 4))
out = open(D + 'out.txt').read()
blocks = {}
for chunk in out.split('\n--- ')[1:]:
    head = chunk.split('\n', 1)[0]
    m = re.match(r'Example (9\.\d+):', head)
    if m:
        blocks[m.group(1)] = ('--- ' + chunk).rstrip('\n')
def rep(m):
    return '```text\n' + blocks[m.group(1)] + '\n```'
text = re.sub(r'<<OUT (9\.\d+)>>', rep, text)
assert '<<OUT' not in text

def slug(h):
    v = unicodedata.normalize('NFKD', h).encode('ascii', 'ignore').decode()
    v = re.sub(r'[^\w\s-]', '', v).strip().lower()
    return re.sub(r'[-\s]+', '-', v)
anchors = {}
for line in text.splitlines():
    m = re.match(r'#{2,3} (9(?:\.\d+)+) (.*)', line)
    if m:
        anchors[m.group(1)] = slug(m.group(1) + ' ' + m.group(2))
# link §9.x.y and "Sub chapter(s) 9.x" not already inside a link, outside headings
lines = text.split('\n')
for i, line in enumerate(lines):
    if line.startswith('#'):
        continue
    line = re.sub(r'(?<!\[)§(9\.\d\.\d)(?!\]\()', lambda m: f'[§{m.group(1)}](#{anchors[m.group(1)]})', line)
    line = re.sub(r'(?<!\[)Sub chapter (9\.\d)\b(?!\]\()', lambda m: f'[Sub chapter {m.group(1)}](#{anchors[m.group(1)]})', line)
    lines[i] = line
text = '\n'.join(lines)
open(D + '09-gauge-theories.md', 'w').write(text)
print(len(blocks), 'blocks;', len(anchors), 'anchors')
