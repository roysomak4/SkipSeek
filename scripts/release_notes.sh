#!/usr/bin/env bash
# Print draft release notes for VERSION: the hand-written introduction in
# .github/release-notes/vX.Y.Z.md if there is one, then the commits since the
# last release grouped by their feat/fix/perf prefix.
set -euo pipefail
cd "$(dirname "$0")/.."
version=$(tr -d '[:space:]' < internal/version/VERSION)
last=$(scripts/last_release.sh)
intro=.github/release-notes/v$version.md
if [ -f "$intro" ]; then cat "$intro"; echo; fi

if [ -n "$last" ]; then
    commits=$(git log --no-merges --format='%s (%h)' "v$last..HEAD")
    section() { # title, grep options, pattern
        local lines
        lines=$(grep $2 "$3" <<< "$commits" || true)
        [ -z "$lines" ] || printf '## %s\n\n%s\n\n' "$1" "$(sed 's/^/- /' <<< "$lines")"
    }
    section "New" -E '^feat\b'
    section "Fixed" -E '^fix\b'
    section "Faster" -E '^perf\b'
    section "Other changes" -vE '^(feat|fix|perf)\b'
fi

cat <<END
## Download

Pick the file for your system below: \`darwin\` is macOS (\`arm64\` for Apple Silicon, \`amd64\` for Intel). Make it executable on macOS and Linux with \`chmod +x\`, and check it with \`--version\`. \`SHA256SUMS\` holds the checksums; on Linux, \`sha256sum --ignore-missing -c SHA256SUMS\` verifies a download.
END
if [ -n "$last" ]; then
    printf '\n**Full changelog**: https://github.com/%s/compare/v%s...v%s\n' "${GITHUB_REPOSITORY:-roysomak4/SkipSeek}" "$last" "$version"
fi
