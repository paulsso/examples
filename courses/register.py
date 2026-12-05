#!/usr/bin/env python3
"""Register one course in its worktree: root Makefile, root README, site.toml,
site/tests/test_ssg.py and the course-book STATUS.md.

    python3 ~/scratch/qc/register.py <course-dir> [worktree-root]
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path.home() / "scratch/qc"))
from courses import COURSES  # noqa: E402

HIGHLIGHTS = {
    "quantum-mechanics": "Planck and Wien's 4.965, Δx·Δp in the box, tunneling by transfer matrices, Rabi oscillations, hydrogen, helium's 27/16, CHSH 2√2",
    "advanced-quantum-mechanics": "Kramers degeneracy, Clebsch–Gordan, the golden rule, Berry phase −Ω/2, partial waves, WKB, path integrals, Lindblad decoherence, Grover, Dirac hydrogen",
    "quantum-field-theory": "the 1D Casimir −π/24L, asymptotic perturbation series, e⁺e⁻ → μ⁺μ⁻ at 86.8 nb/s, Klein–Nishina, running α, Schwinger's α/2π, the Higgs mechanism",
    "quantum-field-dynamics": "Gaussian and Grassmann integrals, lattice propagators, β = 3λ²/16π², Wilson–Fisher ε-expansion, Coleman–Weinberg, asymptotic freedom, π⁰ → γγ, lattice Monte Carlo",
}
TRACK = '''
[[tracks]]
title = "Quantum physics"
blurb = "Quantum mechanics and quantum field theory, from Planck's law to the renormalization group: each chapter with a notebook to explore and every quoted number checked by a program."
courses = [
]
'''
ORDER = [c["dir"] for c in COURSES]


def main() -> None:
    cdir = sys.argv[1]
    c = next(x for x in COURSES if x["dir"] == cdir)
    root = Path(sys.argv[2]) if len(sys.argv) > 2 else Path.home() / "Projects/examples-wt" / cdir

    # Root Makefile: COURSES list (alphabetical, as it is now).
    mk = root / "Makefile"
    s = mk.read_text()
    m = re.search(r"COURSES := (.*?)\n\n", s, re.S)
    names = m.group(1).replace("\\", " ").split()
    if cdir not in names:
        names = sorted(names + [cdir])
        lines, cur = [], "COURSES :="
        for n in names:
            if len(cur) + 1 + len(n) > 78:
                lines.append(cur + " \\")
                cur = "          "
            cur += " " + n
        lines.append(cur)
        s = s[:m.start()] + "\n".join(lines) + "\n\n" + s[m.end():]
        mk.write_text(s)

    # Root README: course table row (alphabetical).
    rd = root / "README.md"
    s = rd.read_text()
    row = f"| [{cdir}]({cdir}/) | Python, Jupyter | {len(c['chapters'])} | {HIGHLIGHTS[cdir]} |"
    if f"[{cdir}]" not in s:
        # Insert before the first later quantum course (course order), else before rust-embedded.
        later = [d for d in ORDER[ORDER.index(cdir) + 1:] if f"| [{d}]({d}/)" in s]
        anchor = f"| [{later[0]}]({later[0]}/)" if later else "| [rust-embedded](rust-embedded/)"
        s = s.replace(anchor, row + "\n" + anchor, 1)
        rd.write_text(s)

    # site.toml: the Quantum physics track.
    st = root / "site/site.toml"
    s = st.read_text()
    if 'title = "Quantum physics"' not in s:
        s = s.rstrip("\n") + "\n" + TRACK
    entry = f'  {{ dir = "{cdir}", short = "{c["short"]}", lang = "Python · Jupyter" }},'
    if f'dir = "{cdir}"' not in s:
        m = re.search(r'(title = "Quantum physics".*?courses = \[\n)(.*?)(\]\n)', s, re.S)
        entries = [l for l in m.group(2).splitlines() if l.strip()] + [entry]
        entries.sort(key=lambda l: ORDER.index(re.search(r'dir = "([^"]+)"', l).group(1)))
        s = s[:m.start()] + m.group(1) + "\n".join(entries) + "\n" + m.group(3) + s[m.end():]
    st.write_text(s)

    # site test: expected chapter counts.
    tt = root / "site/tests/test_ssg.py"
    s = tt.read_text()
    if f'"{cdir}": ' not in s:
        m = re.search(r"(expected = \{.*?)(\})", s, re.S)
        s = s[:m.end(1)].rstrip() + f',\n                    "{cdir}": {len(c["chapters"])}' + "}" + s[m.end():]
        tt.write_text(s)

    # course-book STATUS.md: a row in "Courses without a book yet".
    sm = root / ".claude/skills/course-book/STATUS.md"
    s = sm.read_text()
    srow = f"| {cdir} | {len(c['chapters'])} | Python + Jupyter notebooks (requirements.txt) | notebook course: the module `{c['module']}.py` is the material, not a main program; examples can import it |"
    if f"| {cdir} |" not in s:
        s = s.replace("| kubernetes-devsecops | 12 | YAML/shell (Makefile) | same offline constraint |",
                      "| kubernetes-devsecops | 12 | YAML/shell (Makefile) | same offline constraint |\n" + srow, 1)
        sm.write_text(s)
    print(f"registered {cdir}")


if __name__ == "__main__":
    main()
