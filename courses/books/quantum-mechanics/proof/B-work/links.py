import re, sys, os, unicodedata
d = sys.argv[1]
files = sorted(f for f in os.listdir(d) if f.endswith('.md'))
def slug(h):
    s = h.strip().lower()
    s = re.sub(r'[^\w\- ]', '', s)   # keep unicode word chars
    return s.replace(' ', '-')
anchors = {}
for f in files:
    a = {}
    for line in open(os.path.join(d, f)):
        m = re.match(r'^(#+)\s+(.*)', line)
        if m:
            s = slug(m.group(2)); k = s; i = 1
            while k in a: k = f"{s}-{i}"; i += 1
            a[k] = m.group(2)
    anchors[f] = a
link = re.compile(r'\[([^\]]+)\]\(([^)#]*)(#[^)]*)?\)')
for f in files:
    incode = False
    for n, line in enumerate(open(os.path.join(d, f)), 1):
        if line.startswith('```'): incode = not incode
        if incode: continue
        for m in link.finditer(line):
            text, target, anc = m.group(1), m.group(2) or f, (m.group(3) or '')[1:]
            if target.startswith('http'): continue
            if target not in anchors: print(f, n, 'BAD FILE', m.group(0)); continue
            if anc and anc not in anchors[target]: print(f, n, 'BAD ANCHOR', m.group(0))
            chap = int(target[:2])
            tm = re.match(r'(?:§|Section |Sub ?chapter )(\d+)(?:\.(\d+))?(?:\.(\d+))?', text)
            cm = re.match(r'Chapter (\d+)$', text)
            if cm:
                if int(cm.group(1)) != chap: print(f, n, 'CHAPTER MISMATCH', m.group(0))
                if anc: print(f, n, 'CHAPTER->SECTION', m.group(0)[:100])
            if tm:
                nums = [x for x in tm.groups() if x]
                if int(nums[0]) != chap: print(f, n, 'SEC CHAPTER MISMATCH', m.group(0))
                elif anc and not anc.startswith(''.join(nums)+'-'): print(f, n, 'SEC ANCHOR MISMATCH', m.group(0))
