#!/bin/bash
# Merge one course branch into the combined worktree, resolving the shared
# registration files by keeping ours and re-registering the incoming course.
set -e
c=$1
cd ~/Projects/examples-wt/quantum-courses
shared="Makefile README.md site/site.toml site/tests/test_ssg.py .claude/skills/course-book/STATUS.md"
if ! git merge -q --no-edit "course-$c" 2>/dev/null; then
  for f in $shared; do git checkout --ours -- "$f" 2>/dev/null || true; done
  conflicted=$(git diff --name-only --diff-filter=U)
  for f in $conflicted; do case " $shared " in *" $f "*) ;; *) echo "UNEXPECTED CONFLICT: $f"; exit 1;; esac; done
  python3 ~/scratch/qc/register.py "$c" ~/Projects/examples-wt/quantum-courses
  git add $shared
  git commit -q --no-edit
fi
git log --oneline -1
