import sys
def edit(fname, pairs, drop_ex=()):
    s = open(fname).read()
    s = s.replace('</content>\n</invoke>\n', '').replace('</content>\n</invoke>', '')
    paras = s.split('\n\n')
    for prefix, new in pairs:
        hits = [i for i, p in enumerate(paras) if p.startswith(prefix)]
        assert len(hits) == 1, (prefix[:50], len(hits))
        paras[hits[0]] = new
    paras = [p for p in paras if p is not None and p != '\x00']
    s = '\n\n'.join(p for p in paras if p != '')
    for n in drop_ex:
        a = s.index(f'**Exercise 12.{n}.**')
        b = s.index('</details>', a) + len('</details>')
        s = s[:a] + s[b:].lstrip('\n')
    s = s.rstrip('\n') + '\n'
    open(fname, 'w').write(s)
