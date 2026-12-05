#!/usr/bin/env python3
"""Install the Python book infrastructure in a notebook course (run from the worktree root).

    python3 ~/scratch/qc/books/install_book_infra.py <course> [<course> ...]

Copies book_check.py into <course>/book/examples/, adds book/examples/build/
to the course's .gitignore, and adds a `book-check` target (plus the build
directory to `clean`) to the course Makefile.
"""
import shutil
import sys
from pathlib import Path

HELPER = Path(__file__).with_name("book_check.py")

TARGET = '''
# The book (book/NN-*.md): one self-checking Python program per chapter,
# book/examples/chNN.py (helpers in book/examples/book_check.py). Each runs
# through a small wrapper, book/examples/build/chNN, which is the path
# site/book_check.py executes. 12 chapters: ~12,000 words each keeps the book
# within 300-400 pages.
BOOK_TARGET_WORDS ?= 11500-12500
BOOK_SRCS := $(wildcard book/examples/ch[0-9][0-9].py)
BOOK_BINS := $(patsubst book/examples/%.py,book/examples/build/%,$(BOOK_SRCS))

book/examples/build/%: book/examples/%.py
\t@mkdir -p $(dir $@)
\t@printf '#!/bin/sh\\nexec env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $(PYTHON) -B "$$(dirname "$$0")/../$*.py" "$$@"\\n' > $@
\t@chmod +x $@

.PHONY: book-check
book-check: $(if $(CH),book/examples/build/ch$(shell printf '%02d' $(CH)),$(BOOK_BINS))
\t$(PYTHON) ../site/book_check.py COURSE --target $(BOOK_TARGET_WORDS) $(if $(CH),--chapter $(CH))
'''


def install(course: str) -> None:
    root = Path(course)
    (root / "book" / "examples").mkdir(parents=True, exist_ok=True)
    shutil.copy(HELPER, root / "book" / "examples" / "book_check.py")
    gi = root / ".gitignore"
    text = gi.read_text() if gi.exists() else ""
    if "book/examples/build/" not in text:
        gi.write_text(text + ("" if text.endswith("\n") or not text else "\n") + "book/examples/build/\n")
    mk = root / "Makefile"
    s = mk.read_text()
    if "book-check:" not in s:
        s = s.replace("#   make clean  - remove executed notebooks and caches",
                      "#   make book-check [CH=3] - run the book's example programs (book/examples/chNN.py)\n"
                      "#                 and check every chapter's structure and quoted outputs\n"
                      "#   make clean  - remove executed notebooks and caches")
        s = s.replace("notebooks/.ipynb_checkpoints\n",
                      "notebooks/.ipynb_checkpoints book/examples/build book/examples/__pycache__\n", 1)
        s = s.rstrip("\n") + "\n" + TARGET.replace("COURSE", course)
        mk.write_text(s)
    print("installed", course)


if __name__ == "__main__":
    for c in sys.argv[1:]:
        install(c)
