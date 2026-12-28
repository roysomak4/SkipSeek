#!/usr/bin/env bash
# Set the next version in internal/version/VERSION.
#
#   bump_version.sh patch|minor|major   next version after the last release
#   bump_version.sh X.Y.Z               this exact version
#
# patch/minor/major count from the last released tag, not from the file, so
# bumping twice before a release does not skip a number.
set -euo pipefail
cd "$(dirname "$0")/.."
file=internal/version/VERSION
current=$(tr -d '[:space:]' < "$file")
git fetch --quiet --tags origin 2>/dev/null || echo "warning: could not fetch tags; using local ones" >&2
last=$(scripts/last_release.sh)

case "${1:-}" in
    patch|minor|major)
        [ -n "$last" ] || { echo "error: nothing released yet; the first release is $current. To change it, give an exact X.Y.Z" >&2; exit 1; }
        IFS=. read -r major minor patch <<< "$last"
        case "$1" in
            patch) next=$major.$minor.$((patch + 1)) ;;
            minor) next=$major.$((minor + 1)).0 ;;
            major) next=$((major + 1)).0.0 ;;
        esac
        # Never lower a bigger bump that is already waiting for release.
        if [ "$(printf '%s\n' "$current" "$next" | sort -V | tail -n 1)" = "$current" ]; then
            echo "VERSION is already $current (last release: $last); left unchanged"
            exit 0
        fi ;;
    *)
        next=${1:-}
        [[ $next =~ ^(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)$ ]] \
            || { echo "usage: $(basename "$0") patch|minor|major|X.Y.Z" >&2; exit 2; } ;;
esac
echo "$next" > "$file"
echo "VERSION: $current -> $next (last release: ${last:-none})"
