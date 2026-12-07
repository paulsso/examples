# ============================================================================
# Makefile for the Quantum Field Dynamics: Path Integrals, Renormalization and the Renormalization Group course.
#
# Targets:
#   make run    - execute every chapter notebook into out/ (needs Jupyter)
#   make theory - run theory_examples.py (THEORY.md's worked examples, self-checking;
#                 single-threaded BLAS: faster for these small matrices)
#   make deps   - install the dependencies (requirements.txt)
#   make book-check [CH=3] - run the book's example programs (book/examples/chNN.py)
#                 and check every chapter's structure and quoted outputs
#   make clean  - remove executed notebooks and caches
# ============================================================================

PYTHON ?= python3
JUPYTER ?= $(PYTHON) -m jupyter

.PHONY: run
run:
	mkdir -p out
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $(JUPYTER) nbconvert --to notebook --execute --output-dir out notebooks/*.ipynb

.PHONY: theory
theory:
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $(PYTHON) -B theory_examples.py

.PHONY: deps
deps:
	$(PYTHON) -m pip install -r requirements.txt

.PHONY: clean
clean:
	rm -rf out __pycache__ notebooks/.ipynb_checkpoints book/examples/build book/examples/__pycache__

# The book (book/NN-*.md): one self-checking Python program per chapter,
# book/examples/chNN.py (helpers in book/examples/book_check.py). Each runs
# through a small wrapper, book/examples/build/chNN, which is the path
# site/book_check.py executes. 12 chapters: ~12,000 words each keeps the book
# within 300-400 pages.
BOOK_TARGET_WORDS ?= 11500-12500
BOOK_SRCS := $(wildcard book/examples/ch[0-9][0-9].py)
BOOK_BINS := $(patsubst book/examples/%.py,book/examples/build/%,$(BOOK_SRCS))

book/examples/build/%: book/examples/%.py
	@mkdir -p $(dir $@)
	@printf '#!/bin/sh\nexec env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $(PYTHON) -B "$$(dirname "$$0")/../$*.py" "$$@"\n' > $@
	@chmod +x $@

.PHONY: book-check
book-check: $(if $(CH),book/examples/build/ch$(shell printf '%02d' $(CH)),$(BOOK_BINS))
	$(PYTHON) ../site/book_check.py quantum-field-dynamics --target $(BOOK_TARGET_WORDS) $(if $(CH),--chapter $(CH))
