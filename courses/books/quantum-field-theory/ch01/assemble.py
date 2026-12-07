import re, sys, os
BOOK = os.path.expanduser('~/Projects/examples-wt/books-qft/quantum-field-theory/book')
FILES = {2: '02-classical-fields.md', 3: '03-canonical-quantization.md', 4: '04-propagators.md',
         5: '05-feynman-diagrams.md', 6: '06-scattering.md', 7: '07-dirac-field.md', 8: '08-photons.md',
         9: '09-qed-tree-level.md', 10: '10-compton-mott-bhabha.md', 11: '11-running-alpha.md',
         12: '12-symmetry-breaking.md'}
out = open('ch01.out').read()
blocks = {}
for chunk in out.split('\n\n'):
    chunk = chunk.strip('\n')
    m = re.match(r'--- Example (\d+\.\d+):', chunk)
    if m:
        blocks[m.group(1)] = chunk
text = ''.join(open(f'part{i}.md').read() for i in (1, 2, 3, 4))
text, n = re.subn(r'@@EX (\d+\.\d+)@@', lambda m: '```text\n' + blocks[m.group(1)] + '\n```', text)
print('filled', n, 'of', len(blocks), file=sys.stderr)
# link chapter mentions of this book whose files exist (not the sister book's "book, Chapter 12")
linked = set()
def link(m):
    k = int(m.group(2))
    if k in FILES and os.path.exists(os.path.join(BOOK, FILES[k])):
        linked.add(k)
        return f'{m.group(1)}[Chapter {k}]({FILES[k]})'
    return m.group(0)
text = text.replace('book, Chapter', '@@SISTER@@')
lines = []
for line in text.split('\n'):
    if line.startswith('#') or line.startswith('```') or line.startswith('    '):
        lines.append(line); continue
    lines.append(re.sub(r'(?<!book, )(?<!\[)(^|[^\w\[])Chapter (\d+)\b(?!\])', link, line))
text = '\n'.join(lines).replace('@@SISTER@@', 'book, Chapter')
print('linked chapters', sorted(linked), file=sys.stderr)
sys.path.insert(0, os.path.expanduser('~/Projects/examples-wt/books-qft/site'))
from ssg.slug import github_slug
anchors = {}
for h in re.findall(r'(?m)^#{2,3} (1\.\d+(?:\.\d+)?) .*$', text):
    pass
for m in re.finditer(r'(?m)^#{2,3} ((1\.\d+(?:\.\d+)?) .*)$', text):
    anchors[m.group(2)] = github_slug(m.group(1))
def selfref(m):
    label, num = m.group(1), m.group(2)
    return f'[{label}{num}](#{anchors[num]})'
body = []
for line in text.split('\n'):
    if line.startswith('#'):
        body.append(line); continue
    body.append(re.sub(r'(?<!\[)(§|Sub chapter )(1\.\d+(?:\.\d+)?)\b', selfref, line))
text = '\n'.join(body)
print('self-links', len(re.findall(r'\]\(#', text)), file=sys.stderr)
open(sys.argv[1], 'w').write(text)
