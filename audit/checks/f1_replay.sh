#!/bin/bash
# Finding F1: run the regeneration sequence twice in a disposable copy and compare
# the example inputs and the reaction results with the intact baseline.
# usage: bash audit/checks/f1_replay.sh <empty directory for the copy> [git revision]
#   without a revision the working tree is copied (the tracked and the new untracked
#   files as they are now; without git, every file except play/ and caches);
#   with one (e.g. 41b1f09) that revision is copied.  Nothing in the repository is written.
# Needs the hr1d environment active.  The copy is left in place for inspection.
# Exit status: 0 only if both passes exit 0 and nothing differs (f1_compare.py); else 1.
set -u
here="$(cd "$(dirname "$0")/../.." && pwd)"
dest="${1:?need an empty directory for the copy}"; rev="${2:-}"
[ -d "$dest" ] && [ -z "$(ls -A "$dest")" ] || { echo "need an empty directory"; exit 2; }
cd "$here"
if [ -n "$rev" ]; then
  git archive "$rev" | tar -x -C "$dest" || exit 2
elif git rev-parse --git-dir >/dev/null 2>&1; then
  { git ls-files -z; git ls-files -z --others --exclude-standard; } \
    | rsync -a --files-from=- --from0 --exclude='/play/' . "$dest/" || exit 2
else
  rsync -a --exclude='/play/' --exclude='.git' --exclude='__pycache__' --exclude='*.egg-info' . "$dest/" || exit 2
fi
cd "$dest"
export PYTHONPATH="$dest/src" MPLBACKEND=Agg
echo "# tree: ${rev:-working tree}$(git -C "$here" rev-parse --short HEAD 2>/dev/null | sed 's/^/ of /')"
python -B "$here/audit/checks/f1_values.py" "$dest" > f1_baseline.json
status=()
for n in 1 2; do
  bash reproduce/run_all.sh > "f1_run$n.log" 2>&1; status+=("$?")
  echo "pass $n: run_all.sh exit ${status[$((n-1))]}"
  grep -n "Error\|Traceback" "f1_run$n.log" | head -3
  python -B "$here/audit/checks/f1_values.py" "$dest" > "f1_after$n.json"
done
python -B "$here/audit/checks/f1_compare.py" f1_baseline.json f1_after1.json f1_after2.json "${status[@]}"
