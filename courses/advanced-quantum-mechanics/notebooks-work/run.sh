#!/usr/bin/env bash
# Generate the given chapters, execute them into out/, and show their text outputs.
set -e
export PATH=~/.venvs/examples/bin:$PATH
W=~/scratch/qc/advanced-quantum-mechanics/notebooks-work
C=~/Projects/examples-wt/advanced-quantum-mechanics/advanced-quantum-mechanics
cd "$W"
python nbgen.py "$@" > /dev/null
for n in "$@"; do
  nb=$(ls "$C"/notebooks/ch$(printf %02d "$n")-*.ipynb)
  start=$(date +%s%N)
  (cd "$C" && jupyter nbconvert --to notebook --execute --output-dir "$W/out" "$nb" 2>&1 | grep -v -e WARNING -e Converting -e Writing) || true
  end=$(date +%s%N)
  echo "== $(basename "$nb"): $(( (end - start) / 1000000 )) ms"
  python show.py "$W/out/$(basename "$nb")"
done
