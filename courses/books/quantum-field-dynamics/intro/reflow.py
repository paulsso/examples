"""Reflow prose paragraphs and list items to 74 columns, keeping code spans,
'Chapter N', tables, fences and indented equations intact."""
import re, sys, textwrap
src, out = sys.argv[1], sys.argv[2]
text = open(src).read()
blocks = re.split(r'(```.*?```)', text, flags=re.S)
P = '\x00'
def protect(s):
    s = re.sub(r'`[^`]*`', lambda m: m.group(0).replace(' ', P), s)
    s = re.sub(r'\bChapters? \d', lambda m: m.group(0).replace(' ', P), s)
    s = re.sub(r'\[[^\]]*\]\([^)]*\)', lambda m: m.group(0).replace(' ', P), s)
    return s
def wrap_par(lines):
    first = lines[0]
    m = re.match(r'(\s*[-*] |\s*\d+\. )', first)
    if m:
        ind = ' ' * len(m.group(1))
        body = ' '.join(l.strip() for l in lines)[len(m.group(1).strip())+1:] if False else None
        joined = first[len(m.group(1)):] + ' ' + ' '.join(l.strip() for l in lines[1:])
        w = textwrap.fill(protect(joined.strip()), width=74, initial_indent=m.group(1), subsequent_indent=ind,
                          break_long_words=False, break_on_hyphens=False)
    else:
        joined = ' '.join(l.strip() for l in lines)
        w = textwrap.fill(protect(joined), width=74, break_long_words=False, break_on_hyphens=False)
    return w.replace(P, ' ')
res = []
for i, b in enumerate(blocks):
    if i % 2:
        res.append(b); continue
    out_lines = []
    lines = b.split('\n')
    cur = []
    def flush():
        if cur:
            out_lines.append(wrap_par(cur)); cur.clear()
    for l in lines:
        if (l.strip() == '' or l.startswith('#') or l.startswith('|') or l.startswith('    ')
                and not re.match(r'\s+\S', l) is None and not cur):
            flush(); out_lines.append(l); continue
        if re.match(r'\s*[-*] |\s*\d+\. ', l) and not l.startswith('    '):
            flush(); cur.append(l); continue
        if l.startswith('    ') and not cur:
            out_lines.append(l); continue
        cur.append(l)
    flush()
    res.append('\n'.join(out_lines))
open(out, 'w').write(''.join(res))
