import re, sys
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qft/site')
from ssg.slug import github_slug
out = open('out.txt').read()
blocks = {}
for m in re.finditer(r'\n--- Example (\S+): ', out):
    start = m.start()+1
    blocks[m.group(1)] = out[start:out.find('\n\n', start)]
text = ''.join(open(f'part{i}.md').read() for i in (1,2,3,4))
text = re.sub(r'@@OUT (\S+)@@', lambda m: blocks[m.group(1)], text)

# in-chapter section links
anchors = {}
for h in re.findall(r'(?m)^#{2,3} (9\.[\d.]+ .*)$', text):
    anchors[h.split()[0]] = github_slug(h)
def sec(m):
    n = m.group(1)
    return f'[§{n}](#{anchors[n]})'
lines = text.split('\n')
for i, l in enumerate(lines):
    if l.startswith('#'):
        continue
    lines[i] = re.sub(r'(?<!\[)(?<!book, )§(9\.\d(?:\.\d)?)(?![\d.]*\])', sec, l)
text = '\n'.join(lines)

S = {
 '04': '04-propagators.md', '02': '02-classical-fields.md', '05': '05-feynman-diagrams.md', '06': '06-scattering.md', '07': '07-dirac-field.md',
 '08': '08-photons.md', '10': '10-compton-mott-bhabha.md', '11': '11-running-alpha.md'}
def L(label, ch, head=None):
    tgt = S[ch] + ('#' + github_slug(head) if head else '')
    return f'[{label}]({tgt})'
links = [
 ("Chapter 7 gave the Dirac field", L("Chapter 7", '07') + " gave the Dirac field"),
 ("Chapter 8 the photon and", L("Chapter 8", '08') + " the photon and"),
 ("Chapter 5 the Feynman diagrams", L("Chapter 5", '05') + " the Feynman diagrams"),
 ("Chapter 6 the road", L("Chapter 6", '06') + " the road"),
 ("Chapter 10 applies the same rules", L("Chapter 10", '10') + " applies the same rules"),
 ("Chapter 11 goes to one loop", L("Chapter 11", '11') + " goes to one loop"),
 ("By Noether's theorem (Chapter 2)", "By Noether's theorem ([§2.3.3](" + S['02'] + "#" + github_slug("2.3.3 The U(1) Charge of the Complex Field") + "))"),
 ("the Maxwell term of Chapter 8", "the Maxwell term of " + L("§8.1.3", '08', "8.1.3 Minimal Coupling")),
 ("out of four components in Chapter 8", "out of four components in " + L("§8.1.2", '08', "8.1.2 Gauge Invariance and Degrees of Freedom")),
 ("By Chapters 5 and 6 the amplitude", "By " + L("§5.3.3", '05', "5.3.3 Connected Diagrams and Vacuum Bubbles") + " and " + L("§6.2.3", '06', "6.2.3 What Contributes to M") + " the amplitude"),
 ("In `φ⁴` (Chapter 5)", "In `φ⁴` (" + L("§5.3.2", '05', "5.3.2 Symmetry Factors") + ")"),
 ("Chapter 7's mode expansion", "The mode expansion of " + L("§7.4.1", '07', "7.4.1 Mode Expansion and the Sign Problem")),
 ("Feynman propagator of Chapter 8", "Feynman propagator of " + L("§8.3.3", '08', "8.3.3 The Photon Propagator")),
 ("that Chapter 6 strips off", "that " + L("§6.1.2", '06', "6.1.2 The S-Matrix and the Invariant Amplitude") + " strips off"),
 ("every process of Chapter 10 does", "every process of " + L("Chapter 10", '10') + " does"),
 ("Fermion fields anticommute (Chapter 7)", "Fermion fields anticommute (" + L("§7.4.1", '07', "7.4.1 Mode Expansion and the Sign Problem") + ")"),
 ("(Chapter 10) the s-channel", "(" + L("§10.4.1", '10', "10.4.1 Two Diagrams and a Fermi Sign") + ") the s-channel"),
 ("**Ward identity** of Chapter 8", "**Ward identity** of " + L("§8.3.2", '08', "8.3.2 The Ward Identity")),
 ("The Mandelstam variables of Chapter 6", "The Mandelstam variables of " + L("§6.4.1", '06', "6.4.1 Mandelstam Invariants")),
 ("give Chapter 7's spinors", "give the spinors of " + L("§7.2.2", '07', "7.2.2 Plane-Wave Spinors u and v")),
 ("by the **completeness relation**", "by the **completeness relation** of " + L("§7.2.3", '07', "7.2.3 Spin Sums and Completeness")),
 ("(the advanced quantum mechanics book, §12.2.1)", "(the advanced quantum mechanics book, §12.2.1, and " + L("§7.3.1", '07', "7.3.1 The Trace Theorems") + ")"),
 ("CM frame, Chapter 6 derived", "CM frame, " + L("§6.3.3", '06', "6.3.3 The CM Cross Section and Laboratory Units") + " derived"),
 ("The chirality projectors of Chapter 7", "The chirality projectors of " + L("§7.3.2", '07', "7.3.2 Charge Conjugation, Parity and Chirality")),
 ("It is the scalar propagator of Chapter 4", "It is the scalar propagator of " + L("§4.3.2", '04', "4.3.2 Retarded, Feynman and Advanced")),
 ("The `iε` is Chapter 4's small friction", "The `iε` is the small friction of " + L("§4.3.3", '04', "4.3.3 Feynman's Reading and the Vacuum")),
 ("Chapter 11 treats this initial-state radiation", L("Chapter 11", '11') + " treats this initial-state radiation"),
 ("in proportion to `N_c Q_q²` (Chapter 11)", "in proportion to `N_c Q_q²` (" + L("§11.3.3", '11', "11.3.3 The Running Coupling") + ")"),
]
for a, b in links:
    assert text.count(a) >= 1, a
    text = text.replace(a, b, 1)
# remaining plain chapter mentions -> links (only to chapters whose files exist)
import os
book = '/home/oskar/Projects/examples-wt/books-qft/quantum-field-theory/book/'
files = {f[:2]: f for f in os.listdir(book) if f.endswith('.md')}
def chap(m):
    n = int(m.group(1)); key = f'{n:02d}'
    if n == 9 or key not in files:
        return m.group(0)
    return f'[Chapter {n}]({files[key]})'
lines = text.split('\n')
for i, l in enumerate(lines):
    if l.startswith('#'):
        continue
    lines[i] = re.sub(r'(?<![\[\w])Chapter (\d+)(?![\d\]])', chap, l)
text = '\n'.join(lines)
open('09-qed-tree-level.md','w').write(text)
