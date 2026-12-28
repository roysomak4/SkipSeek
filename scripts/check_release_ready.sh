#!/usr/bin/env bash
# Fail unless the current commit may go to main: VERSION must be X.Y.Z, and
# higher than the last release if anything that ends up in the binary changed.
set -euo pipefail
cd "$(dirname "$0")/.."
version=$(tr -d '[:space:]' < internal/version/VERSION)
[[ $version =~ ^(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)$ ]] \
    || { echo "VERSION is '$version', want X.Y.Z" >&2; exit 1; }
last=$(scripts/last_release.sh)
if [ -z "$last" ]; then
    echo "ready: $version will be the first release"
elif [ "$version" = "$last" ]; then
    changed=$(git diff --name-only "v$last" HEAD -- cmd internal go.mod go.sum ':(exclude)*_test.go')
    if [ -n "$changed" ]; then
        printf 'The app changed since v%s but VERSION is still %s:\n%s\n' "$last" "$last" "$changed" >&2
        echo "Run make bump-patch, bump-minor or bump-major and merge it into test." >&2
        exit 1
    fi
    echo "ready: the app is unchanged since v$last, so no new release will be made"
elif [ "$(printf '%s\n' "$version" "$last" | sort -V | tail -n 1)" = "$version" ]; then
    echo "ready: $version will follow $last"
else
    echo "VERSION $version is lower than the last release $last" >&2
    exit 1
fi
