# ============================================================================
# Makefile for the Quantum Field Dynamics: Path Integrals, Renormalization and the Renormalization Group course.
#
# Targets:
#   make run    - execute every chapter notebook into out/ (needs Jupyter)
#   make theory - run theory_examples.py (THEORY.md's worked examples, self-checking;
#                 single-threaded BLAS: faster for these small matrices)
#   make deps   - install the dependencies (requirements.txt)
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
	rm -rf out __pycache__ notebooks/.ipynb_checkpoints
