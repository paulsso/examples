# ============================================================================
# Makefile for the C++ game engine course examples.
#
# Targets:
#   make          - build the `main` binary (default)
#   make run      - build and run it
#   make debug    - build with debug symbols and no optimization
#   make book-check [CH=3] - build the book's example programs (C++20 with
#                   ASan+UBSan), run them, and check every chapter's
#                   structure and quoted outputs
#   make theory   - build and run theory_examples (the THEORY.md worked
#                   examples, self-checking) at -O2 and under ASan+UBSan
#   make clean    - remove build artifacts
# ============================================================================

# The compiler to use. Override on the command line: `make CXX=clang++`.
CXX      = g++

# Compiler flags:
#   -std=c++17  use the C++17 standard
#   -Wall       enable the common warnings
#   -Wextra     enable extra warnings
#   -pedantic   warn on non-standard extensions
#   -O2         optimize (matters for the Chapter 7 benchmarks)
#   -pthread    enable std::thread support (Chapter 14)
CXXFLAGS ?= -std=c++17 -Wall -Wextra -pedantic -O2 -pthread

TARGET   = main
SRCS     = main.cpp

.PHONY: all
all: $(TARGET)

$(TARGET): $(SRCS)
	$(CXX) $(CXXFLAGS) -o $@ $^

.PHONY: run
run: $(TARGET)
	./$(TARGET)

# Debug build: -g embeds debugger info, -O0 keeps code un-optimized so
# stepping in gdb matches the source line by line.
.PHONY: debug
debug: CXXFLAGS = -std=c++17 -Wall -Wextra -pedantic -g -O0 -pthread
debug: clean $(TARGET)

# ---------------------------------------------------------------------------
# THEORY.md companion. Same warning flags; C++20 for concepts (Chapter 4).
# theory_devirt.cpp is only compiled to assembly: theory_examples reads the
# .s file and asserts which virtual calls the optimizer devirtualized (Ch. 5).
# The sanitized build shrinks the benchmarks and skips timing assertions.
# ---------------------------------------------------------------------------
THEORY_CXXFLAGS = -std=c++20 -Wall -Wextra -pedantic -O2 -pthread

theory_examples: theory_examples.cpp
	$(CXX) $(THEORY_CXXFLAGS) -o $@ $<

theory_examples-sanitized: theory_examples.cpp
	$(CXX) -std=c++20 -Wall -Wextra -pedantic -g -O1 -pthread \
		-fsanitize=address,undefined -fno-sanitize-recover=undefined \
		-fno-omit-frame-pointer -o $@ $<

theory_devirt.s: theory_devirt.cpp
	$(CXX) $(THEORY_CXXFLAGS) -S -fno-asynchronous-unwind-tables \
		-fcf-protection=none -o $@ $<

.PHONY: theory
theory: theory_examples theory_examples-sanitized theory_devirt.s
	./theory_examples theory_devirt.s
	./theory_examples-sanitized theory_devirt.s > /dev/null \
		&& echo "sanitized theory run (ASan+UBSan): CLEAN"

.PHONY: clean
clean:
	rm -f $(TARGET) theory_examples theory_examples-sanitized theory_devirt.s

# ---------------------------------------------------------------------------
# The book (book/NN-*.md): one self-checking example program per chapter,
# C++20 with AddressSanitizer and UBSan, like the sanitized theory build.
# 15 chapters: ~10,000 words each keeps the book within 300-400 pages.
BOOK_CXXFLAGS = -std=c++20 -Wall -Wextra -pedantic -O1 -g -pthread \
                -fsanitize=address,undefined -fno-sanitize-recover=undefined
BOOK_TARGET_WORDS = 9500-10500
BOOK_SRCS := $(wildcard book/examples/ch[0-9][0-9].cpp)
BOOK_BINS := $(patsubst book/examples/%.cpp,book/examples/build/%,$(BOOK_SRCS))

book/examples/build/%: book/examples/%.cpp book/examples/book_check.h main.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(BOOK_CXXFLAGS) -Ibook/examples -o $@ $<

.PHONY: book-check
book-check: $(if $(CH),book/examples/build/ch$(shell printf '%02d' $(CH)),$(BOOK_BINS))
	python3 ../site/book_check.py cpp-game-engine --target $(BOOK_TARGET_WORDS) $(if $(CH),--chapter $(CH))
