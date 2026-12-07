# ============================================================================
# Makefile for the C programming course examples.
#
# Targets:
#   make          - build the `main` binary (default)
#   make run      - build and run it
#   make debug    - build with debug symbols and no optimization
#   make book-check [CH=3] - build the book's example programs (with the
#                   sanitizers), run them, and check every chapter's structure
#                   and quoted outputs
#   make theory   - build and run theory_examples.c (the self-checking worked
#                   examples of THEORY.md) under AddressSanitizer + UBSan
#   make clean    - remove build artifacts and demo output files
# ============================================================================

# The compiler to use. Override on the command line: `make CC=clang`.
CC       = gcc

# Compiler flags:
#   -std=c11    use the C11 standard
#   -Wall       enable the common warnings
#   -Wextra     enable extra warnings
#   -pedantic   warn on non-standard extensions
#   -O2         optimize
CFLAGS  ?= -std=c11 -Wall -Wextra -pedantic -O2

# Linker flags: -lm links the math library (needed for sqrt).
LDLIBS   = -lm

# Name of the output binary and its sources.
TARGET   = main
SRCS     = main.c

# The default target: `make` with no arguments builds this.
.PHONY: all
all: $(TARGET)

# Rule: the binary depends on the sources; rebuild when they change.
# $@ expands to the target name, $^ to all prerequisites.
$(TARGET): $(SRCS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

# Convenience target to build and run in one step.
.PHONY: run
run: $(TARGET)
	./$(TARGET)

# Debug build: -g embeds debugger info, -O0 keeps code un-optimized so
# stepping in gdb matches the source line by line.
.PHONY: debug
debug: CFLAGS = -std=c11 -Wall -Wextra -pedantic -g -O0
debug: clean $(TARGET)

# The theory examples #include main.c (to reach its static functions), so
# they rebuild whenever either file changes. Same flags as the course, plus
# the sanitizers; -fno-sanitize-recover makes any UB report a hard failure.
THEORY_TARGET = theory_examples
THEORY_CFLAGS = $(CFLAGS) -fsanitize=address,undefined -fno-sanitize-recover=undefined

$(THEORY_TARGET): theory_examples.c $(SRCS)
	$(CC) $(THEORY_CFLAGS) -o $@ theory_examples.c $(LDLIBS)

.PHONY: theory
theory: $(THEORY_TARGET)
	./$(THEORY_TARGET)

# Remove everything the build (and the file I/O demo) can produce.
.PHONY: clean
clean:
	rm -f $(TARGET) $(THEORY_TARGET) course_demo.txt students.bin

# ---------------------------------------------------------------------------
# The book (book/NN-*.md): one self-checking example program per chapter,
# built like the theory examples: course flags plus ASan and UBSan.
BOOK_SRCS := $(wildcard book/examples/ch[0-9][0-9].c)
BOOK_BINS := $(patsubst book/examples/%.c,book/examples/build/%,$(BOOK_SRCS))

book/examples/build/%: book/examples/%.c book/examples/book_check.h $(SRCS)
	@mkdir -p $(dir $@)
	$(CC) $(THEORY_CFLAGS) -Ibook/examples -o $@ $< $(LDLIBS)

.PHONY: book-check
book-check: $(if $(CH),book/examples/build/ch$(shell printf '%02d' $(CH)),$(BOOK_BINS))
	python3 ../site/book_check.py c-programming $(if $(CH),--chapter $(CH))
