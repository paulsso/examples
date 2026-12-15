# ============================================================================
# Top-level Makefile: run every course's self-checking theory examples.
#
#   make theory          - run `make theory` in every course (CI gate)
#   make theory-<course> - run one course, e.g. make theory-python-audio
#   make list            - print the course directories
#   make site            - build the course website into _site/
#   make site-serve      - build it and serve on http://localhost:8000
#   make site-test       - the site generator's tests (incl. a full link crawl)
#   make site-deps       - install the generator's two Python dependencies
#   make pdf             - typeset every course as a PDF book into _pdf/
#   make book-check      - check every course book (structure + quoted outputs)
#   make pdf-deps        - install WeasyPrint for the PDF books
# ============================================================================

COURSES := advanced-quantum-mechanics algorithms analog-synthesis \
           c-cpp-patterns c-programming computational-physics cpp-game-engine \
           kubernetes-devsecops kubernetes-web python-audio python-fluids \
           quantum-field-dynamics quantum-field-theory quantum-mechanics \
           radar-engineering rust-embedded statistical-inference

.PHONY: theory list site site-serve site-test site-deps pdf pdf-deps book-check $(addprefix theory-,$(COURSES))

theory: $(addprefix theory-,$(COURSES))
	@echo "All $(words $(COURSES)) courses: theory examples passed."

$(addprefix theory-,$(COURSES)): theory-%:
	@echo "==== $* ===="
	@$(MAKE) --no-print-directory -C $* theory

list:
	@printf '%s\n' $(COURSES)

site:
	python3 site/build.py

site-serve:
	python3 site/build.py --serve

site-test:
	python3 -m unittest discover -s site/tests

site-deps:
	python3 -m pip install -r site/requirements.txt

pdf:
	python3 site/pdf.py

pdf-deps:
	python3 -m pip install -r site/requirements-pdf.txt

# Courses whose book has chapters (book/NN-*.md); a book/ folder alone doesn't count.
BOOK_COURSES := $(sort $(foreach c,$(COURSES),$(if $(wildcard $(c)/book/[0-9][0-9]-*.md),$(c))))

book-check:
	@for c in $(BOOK_COURSES); do echo "==== $$c book"; $(MAKE) --no-print-directory -C $$c book-check || exit 1; done
