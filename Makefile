# ============================================================================
# Top-level Makefile: run every course's self-checking theory examples.
#
#   make theory          - run `make theory` in every course (CI gate)
#   make theory-<course> - run one course, e.g. make theory-python-audio
#   make list            - print the course directories
# ============================================================================

COURSES := algorithms analog-synthesis c-cpp-patterns c-programming \
           computational-physics cpp-game-engine kubernetes-devsecops \
           kubernetes-web python-audio python-fluids rust-embedded

.PHONY: theory list $(addprefix theory-,$(COURSES))

theory: $(addprefix theory-,$(COURSES))
	@echo "All $(words $(COURSES)) courses: theory examples passed."

$(addprefix theory-,$(COURSES)): theory-%:
	@echo "==== $* ===="
	@$(MAKE) --no-print-directory -C $* theory

list:
	@printf '%s\n' $(COURSES)
