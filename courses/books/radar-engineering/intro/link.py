"""Link every singular 'Chapter N' in the Introduction to its file, if the file exists.
Usage: python3 link.py draft-plain.md OUT.md BOOKDIR"""
import re, sys
from pathlib import Path
src, out, book = sys.argv[1], sys.argv[2], Path(sys.argv[3])
files = {int(p.name[:2]): p.name for p in book.glob('[0-9][0-9]-*.md') if int(p.name[:2]) > 0}
text = Path(src).read_text()
parts = re.split(r'(```.*?```)', text, flags=re.S)
def sub(m):
    n = int(m.group(1))
    return f'[Chapter {n}]({files[n]})' if n in files else m.group(0)
for i in range(0, len(parts), 2):
    parts[i] = re.sub(r'(?<!\[)(?<!its )(?<!course, )Chapter (\d+)(?!\d)(?!\]\()', sub, parts[i])
Path(out).write_text(''.join(parts))
print('linked chapters:', sorted(files))
