# ============================================================================
# Makefile for the computational physics course.
#
# Targets:
#   make          - build the `main` binary
#   make run      - build and run all 12 chapters (writes out/*.dat)
#   make plots    - run + render ASCII plots of the data (./run.sh)
#   make theory   - build and run theory_examples (THEORY.md's worked examples)
#   make book-check [CH=3] - build the book's example programs, run them, and
#                   check every chapter's structure and quoted outputs
#   make debug    - debug build (-g -O0)
#   make clean    - remove binaries and generated data
# ============================================================================

CC      = gcc
CFLAGS ?= -std=c11 -Wall -Wextra -pedantic -O2
LDLIBS  = -lm

TARGET  = main
SRCS    = main.c

.PHONY: all
all: $(TARGET)

$(TARGET): $(SRCS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

.PHONY: run
run: $(TARGET)
	./$(TARGET)

.PHONY: theory
theory: theory_examples
	./theory_examples

theory_examples: theory_examples.c
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

.PHONY: plots
plots: $(TARGET)
	./run.sh

.PHONY: debug
debug: CFLAGS = -std=c11 -Wall -Wextra -pedantic -g -O0
debug: clean $(TARGET)

.PHONY: clean
clean:
	rm -rf $(TARGET) theory_examples out

# ---------------------------------------------------------------------------
# The book (book/NN-*.md): one self-checking example program per chapter.
BOOK_SRCS := $(wildcard book/examples/ch[0-9][0-9].c)
BOOK_BINS := $(patsubst book/examples/%.c,book/examples/build/%,$(BOOK_SRCS))

book/examples/build/%: book/examples/%.c book/examples/book_check.h
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) -Ibook/examples -o $@ $< $(LDLIBS)

.PHONY: book-check
book-check: $(if $(CH),book/examples/build/ch$(shell printf '%02d' $(CH)),$(BOOK_BINS))
	python3 ../site/book_check.py computational-physics $(if $(CH),--chapter $(CH))
