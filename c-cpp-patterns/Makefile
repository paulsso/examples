# ============================================================================
# Makefile for the C/C++ patterns & anti-patterns course.
#
# Targets:
#   make          - build the `main` binary (default)
#   make run      - build and run it
#   make debug    - build with debug symbols and no optimization
#   make sanitize - build with AddressSanitizer + UBSanitizer and run.
#                   Sanitizers are part of the course's message (Chapter 6):
#                   warnings catch bugs at compile time, sanitizers catch
#                   the rest at test time.
#   make theory   - build and run theory_examples (the THEORY.md worked
#                   examples, self-checking) at -O2 and again under
#                   ASan+UBSan; also emits the Chapter 6 assembly it inspects
#   make clean    - remove build artifacts
# ============================================================================

CXX      = g++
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

.PHONY: debug
debug: CXXFLAGS = -std=c++17 -Wall -Wextra -pedantic -g -O0 -pthread
debug: clean $(TARGET)

# ASan finds memory errors (overflows, use-after-free, leaks); UBSan traps
# undefined behavior (signed overflow, bad shifts, misaligned access) as it
# executes. This program is UB-free, so the sanitized run must be clean.
.PHONY: sanitize
sanitize:
	$(CXX) -std=c++17 -Wall -Wextra -pedantic -g -O1 -pthread \
		-fsanitize=address,undefined -fno-omit-frame-pointer \
		-o $(TARGET)-sanitized $(SRCS)
	./$(TARGET)-sanitized > /dev/null && echo "sanitized run: CLEAN"

# ---------------------------------------------------------------------------
# THEORY.md companion. Same warning flags as the course build; the standard
# is C++23 because Chapter 2 measures std::expected. theory_ub.cpp is only
# ever compiled to assembly: the examples binary reads the two .s files and
# asserts which instructions the optimizer deleted (Chapter 6).
# ---------------------------------------------------------------------------
THEORY_CXXFLAGS = -std=c++23 -Wall -Wextra -pedantic -O2 -pthread
THEORY_ASMFLAGS = -std=c++23 -Wall -Wextra -pedantic -O2 -S \
                  -fno-asynchronous-unwind-tables -fcf-protection=none
THEORY_DIALECT  = -fwrapv -fno-strict-aliasing -fno-delete-null-pointer-checks

theory_examples: theory_examples.cpp
	$(CXX) $(THEORY_CXXFLAGS) -o $@ $<

theory_examples-sanitized: theory_examples.cpp
	$(CXX) -std=c++23 -Wall -Wextra -pedantic -g -O1 -pthread \
		-fsanitize=address,undefined -fno-sanitize-recover=undefined \
		-fno-omit-frame-pointer -o $@ $<

theory_ub.s: theory_ub.cpp
	$(CXX) $(THEORY_ASMFLAGS) -o $@ $<

theory_ub_dialect.s: theory_ub.cpp
	$(CXX) $(THEORY_ASMFLAGS) $(THEORY_DIALECT) -o $@ $<

.PHONY: theory
theory: theory_examples theory_examples-sanitized theory_ub.s theory_ub_dialect.s
	./theory_examples theory_ub.s theory_ub_dialect.s
	./theory_examples-sanitized theory_ub.s theory_ub_dialect.s > /dev/null \
		&& echo "sanitized theory run (ASan+UBSan): CLEAN"

.PHONY: clean
clean:
	rm -f $(TARGET) $(TARGET)-sanitized theory_examples theory_examples-sanitized \
		theory_ub.s theory_ub_dialect.s
