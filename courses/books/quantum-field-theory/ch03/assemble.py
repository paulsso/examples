import re, sys
out = open('out.txt').read()
blocks = {}
for part in out.split('\n--- ')[1:]:
    head = part.split('\n', 1)[0]
    m = re.match(r'Example (\d+\.\d+):', head)
    if m:
        body = ('--- ' + part).rstrip('\n')
        blocks[m.group(1)] = body
text = ''.join(open(f'part{i}.md').read().rstrip('\n') + '\n\n' for i in (1, 2, 3, 4))
def repl(mt):
    inner = mt.group(1)
    m = re.match(r'--- Example (\d+\.\d+):', inner)
    if not m:
        sys.exit('text block without example header')
    return '```text\n' + blocks[m.group(1)] + '\n```'
text = re.sub(r'```text\n(.*?)\n```', repl, text, flags=re.S)
open('03-canonical-quantization.md', 'w').write(text.rstrip('\n') + '\n')
print(len(re.findall(r'\w+', re.sub(r"</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?>", " ", text))), 'words')
