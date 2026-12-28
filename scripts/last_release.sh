#!/usr/bin/env bash
# Print the highest released version (from the vX.Y.Z tags) without the "v",
# or nothing if there is no release yet.
set -euo pipefail
git tag --list 'v*' | sed -nE 's/^v([0-9]+\.[0-9]+\.[0-9]+)$/\1/p' | sort -V | tail -n 1
