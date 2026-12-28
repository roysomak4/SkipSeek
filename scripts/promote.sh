#!/usr/bin/env bash
# Release what is on test: fast-forward main to the exact commit tested there.
# GitHub refuses the push unless that commit's checks are green.
set -euo pipefail
cd "$(dirname "$0")/.."
git fetch --quiet --tags origin main test
main=$(git rev-parse origin/main); test=$(git rev-parse origin/test)
[ "$main" != "$test" ] || { echo "main is already at test"; exit 0; }
git merge-base --is-ancestor "$main" "$test" \
    || { echo "error: main has commits that test lacks; merge main into test first" >&2; exit 1; }
echo "main will move to test, $(git rev-parse --short "$test"), version $(git show "$test:internal/version/VERSION"):"
git log --oneline --no-merges "$main..$test"
read -r -p "Push to main? [y/N] " answer
[ "$answer" = y ] || { echo "stopped"; exit 1; }
git push origin "$test:refs/heads/main"
