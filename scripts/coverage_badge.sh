#!/usr/bin/env bash
# Print the README's coverage badge, as shields.io endpoint JSON, from a Go
# coverage profile:  go test -coverprofile=coverage.out ./...
#   coverage_badge.sh coverage.out
set -euo pipefail
pct=$(go tool cover -func="$1" | awk '/^total:/ {sub("%", "", $NF); print $NF}')
[[ $pct =~ ^[0-9]+(\.[0-9]+)?$ ]] || { echo "no total in $1" >&2; exit 1; }
case ${pct%.*} in
    9?|100) color=brightgreen ;;
    8?) color=green ;;
    7?) color=yellow ;;
    *) color=orange ;;
esac
printf '{"schemaVersion":1,"label":"coverage","message":"%s%%","color":"%s"}\n' "$pct" "$color"
