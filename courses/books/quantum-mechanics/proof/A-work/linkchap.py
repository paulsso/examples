import re,sys,glob
files={int(f[:2]):f for f in glob.glob('[0-9][0-9]-*.md')}
def proc(seg):
    # list form: Chapters a(–|,|and)b...
    def lst(m):
        if re.search(r'whose\s*$', seg[:m.start()][-20:]): return m.group(0)
        ws, body = m.group(1), m.group(2)
        parts=re.split(r'(\s*[–,]\s*|\s+and\s+)', body)
        out=''
        for k,pt in enumerate(parts):
            if k%2==1: out+=pt; continue
            n=int(pt)
            out+= (f'[Chapters{ws}{n}]({files[n]})' if k==0 else f'[{n}]({files[n]})')
        return out
    seg=re.sub(r'Chapters(\s+)(\d+(?:(?:\s*[–,]\s*|\s+and\s+)\d+)+)', lst, seg)
    seg=re.sub(r'(?<!\[)Chapter(\s+)(\d+)\b(?!\])', lambda m: f'[Chapter{m.group(1)}{m.group(2)}]({files[int(m.group(2))]})', seg)
    return seg
def run(p, skip_lines=()):
    s=open(p).read()
    # split preserving fences, code spans, links, headings lines
    out=[]; infence=False
    lines=s.split('\n')
    # work on paragraphs: join non-fence text; simpler: tokenize whole text
    tok=re.compile(r'(```.*?```|`[^`]*`|\[[^\]]*\]\([^)]*\)|^#[^\n]*$|^\|[^\n]*$)', re.S|re.M)
    pos=0; res=''
    for m in tok.finditer(s):
        res+=proc(s[pos:m.start()]); res+=m.group(0); pos=m.end()
    res+=proc(s[pos:])
    open(p,'w').write(res)
run(sys.argv[1])
