# ============================================================================
# Makefile for the High Performance Python fluid dynamics course.
#
# Targets:
#   make run    - run the course (default target)
#   make theory - run theory_examples.py (THEORY.md's worked examples, self-checking)
#   make deps   - install the single dependency (numpy)
#   make clean  - remove generated fields and caches
# ============================================================================

PYTHON = python3

.PHONY: run
run:
	$(PYTHON) main.py

.PHONY: theory
theory:
	$(PYTHON) theory_examples.py

.PHONY: deps
deps:
	$(PYTHON) -m pip install -r requirements.txt

.PHONY: clean
clean:
	rm -rf __pycache__
	mkdir -p out
	find out -mindepth 1 ! -name .gitignore ! -name .gitkeep -delete
	touch out/.gitkeep
