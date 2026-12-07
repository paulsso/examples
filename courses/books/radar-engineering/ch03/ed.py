"""Paragraph editing helper: ops read from a spec file.
Spec format: blocks separated by lines '=====';
  DEL <start text>            delete the paragraph beginning with start text
  REP <start text>\n<new paragraph(s)>   replace paragraph
  DELRANGE <start>|||<end start>  delete from paragraph start up to (not incl.) paragraph starting with end
"""
import sys
path, spec = sys.argv[1], open(sys.argv[2]).read()
s = open(path).read()
paras = s.split('\n\n')
def find(start):
    idx = [i for i, p in enumerate(paras) if p.lstrip('\n').startswith(start)]
    if len(idx) != 1:
        sys.exit(f"{len(idx)} matches for {start!r}")
    return idx[0]
for blk in spec.split('\n=====\n'):
    blk = blk.strip('\n')
    if not blk: continue
    head, _, body = blk.partition('\n')
    op, _, arg = head.partition(' ')
    if op == 'DEL':
        paras.pop(find(arg + ('\n' + body if body else '')))
    elif op == 'REP':
        paras[find(arg)] = body.strip('\n')
    elif op == 'DELTOEND':
        del paras[find(arg):]
    elif op == 'DELRANGE':
        a, b = arg.split('|||')
        i, j = find(a), find(b)
        del paras[i:j]
    else:
        sys.exit('bad op ' + op)
open(path, 'w').write('\n\n'.join(paras))
print('ok', path)
