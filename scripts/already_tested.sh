#!/usr/bin/env bash
# Is commit $1 (default: HEAD) the merge of a pull request whose CI passed on
# exactly the same files? Prints "yes" or "no: <reason>".
#
# CI uses this on test, to not repeat a pull request's tests after the merge.
# The files differ when test moved on after the branch was made; then nobody
# has tested the combination yet, and the answer is no.
set -euo pipefail
repo=${GITHUB_REPOSITORY:-roysomak4/SkipSeek}
sha=$(git rev-parse "${1:-HEAD}^{commit}")
no() { echo "no: $*"; exit 0; }

head=$(gh api "repos/$repo/commits/$sha/pulls" \
    --jq "[.[] | select(.merge_commit_sha == \"$sha\" and .base.ref == \"test\")][0].head.sha // empty")
[ -n "$head" ] || no "not the merge of a pull request"

tested=$(gh api "repos/$repo/commits/$head" --jq .commit.tree.sha)
[ "$tested" = "$(git rev-parse "$sha^{tree}")" ] || no "the files differ from those of the pull request"

ok=$(gh api "repos/$repo/commits/$head/check-runs?check_name=ci-ok" \
    --jq '[.check_runs[] | select(.app.slug == "github-actions")] | length > 0 and all(.conclusion == "success")')
[ "$ok" = true ] || no "ci-ok did not pass on the pull request"
echo yes
