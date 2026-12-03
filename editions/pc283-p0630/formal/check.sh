#!/usr/bin/env bash
# Supply the Lean 4.24.0 executable and the matching Mathlib package paths.
set -euo pipefail
cd "$(dirname "$0")"
python3 -B check.py "$@"
lean_bin=${LEAN_BIN:-lean}
lean_version=$("$lean_bin" --version)
printf '%s\n' "$lean_version"
[[ "$lean_version" == *"version 4.24.0,"*"commit 797c613eb9b6d4ec95db23e3e00af9ac6657f24b,"* ]]
build=$(mktemp -d "$PWD/.lean-build.XXXXXXXX")
trap 'rm -rf -- "$build"' EXIT
export LEAN_PATH="$build${LEAN_PATH:+:$LEAN_PATH}"
for mod in Mesh Roster Fixed Face Network; do
    "$lean_bin" -j1 -DwarningAsError=true -o "$build/$mod.olean" "$mod.lean"
done
