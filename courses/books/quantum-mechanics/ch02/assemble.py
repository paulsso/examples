import re, subprocess, sys, os
d = os.path.expanduser('~/scratch/qc/books/quantum-mechanics/ch02')
repo = os.path.expanduser('~/Projects/examples-wt/books/quantum-mechanics')
out = subprocess.run([sys.executable, '-B', f'{repo}/book/examples/ch02.py'], capture_output=True, text=True,
                     env=dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'))
assert out.returncode == 0, out.stderr
blocks = {}
for chunk in out.stdout.split('\n\n'):
    chunk = chunk.strip('\n')
    m = re.match(r'--- Example (2\.\d+):', chunk)
    if m:
        blocks[m.group(1)] = chunk
text = ''.join(open(f'{d}/part{i}.md').read() for i in range(1, 5))
def rep(m):
    return '```text\n' + blocks.pop(m.group(1)) + '\n```'
text = re.sub(r'@@(2\.\d+)@@', rep, text)
assert not blocks, blocks.keys()
text = re.sub(r'\n{3,}', '\n\n', text).rstrip('\n') + '\n'
open(f'{repo}/book/02-schrodinger-equation.md', 'w').write(text)
print('written')

# ---- links: in-chapter sections and other chapters ----
sys.path.insert(0, os.path.expanduser('~/Projects/examples-wt/books/site'))
from ssg.slug import github_slug
path = f'{repo}/book/02-schrodinger-equation.md'
text = open(path).read()
heads = {}
for m in re.finditer(r'(?m)^#{2,3} (2(?:\.\d)+) (.+)$', text):
    heads[m.group(1)] = github_slug(m.group(1) + ' ' + m.group(2))
files = {int(f[:2]): f for f in os.listdir(f'{repo}/book') if re.match(r'\d\d-.*\.md$', f)}
out_lines, in_fence = [], False
for line in text.split('\n'):
    if line.startswith('```'):
        in_fence = not in_fence
    if in_fence or line.startswith('#'):
        out_lines.append(line); continue
    line = re.sub(r'(?<!\[)\b(?:Section|Sub chapter) (2(?:\.\d)+)\b', lambda g: f'[§{g.group(1)}](#{heads[g.group(1)]})', line)
    def chap(g):
        word, nums = g.group(1), g.group(2)
        return word + re.sub(r'\d+', lambda n: f'[{n.group(0)}]({files[int(n.group(0))]})', nums)
    # single chapter: "Chapter N" -> [Chapter N](file)
    line = re.sub(r'(?<!\[)\bChapter (\d+)\b(?!\])', lambda g: f'[Chapter {g.group(1)}]({files[int(g.group(1))]})', line)
    line = re.sub(r'(?<!\[)\b(Chapters )(\d+(?:, \d+)*(?:,? and \d+)?)', chap, line)
    out_lines.append(line)
open(path, 'w').write('\n'.join(out_lines))
print('linked')
