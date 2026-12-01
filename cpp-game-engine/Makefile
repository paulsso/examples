# ============================================================================
# Makefile for the C++ game engine course examples.
#
# Targets:
#   make          - build the `main` binary (default)
#   make run      - build and run it
#   make debug    - build with debug symbols and no optimization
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
