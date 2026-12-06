#!/bin/bash
# Verify one book chapter and commit + push it alone.
#   [BOOK_WT=<worktree>] bash ~/scratch/qc/books/commit_chapter.sh <course> <N>   (N = 0 for the Introduction)
set -e
c=$1; n=$2; nn=$(printf '%02d' "$n")
cd "${BOOK_WT:-$HOME/Projects/examples-wt/books}"
export PATH=~/.venvs/examples/bin:$PATH
f=$(ls $c/book/${nn}-*.md)
if [ "$n" != "0" ]; then
  make -s -C "$c" book-check CH="$n" | tail -2
  files="$f $c/book/examples/ch${nn}.py"
  title=$(head -1 "$f" | sed 's/^# //')
else
  files="$f"; title="Introduction"
fi
# Other chapters may still be in progress: fail only on broken links in THIS file.
base=$(basename "$f" .md)
probs=$(python3 site/build.py --no-strict --out ~/scratch/qc/books/$c/site-commit 2>&1 | grep -E "$c/book/$base" || true)
if [ -n "$probs" ]; then echo "broken links in $base:"; echo "$probs"; exit 1; fi
echo "site build: no broken links in $base"
git add $files
git commit -q -m "$c book: $title

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
for i in 1 2 3 4; do git push -q origin HEAD 2>&1 | tail -1 && break; sleep $((2**i)); done
git log --oneline -1
