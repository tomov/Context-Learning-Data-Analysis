#!/usr/bin/env bash
# Download third-party dependencies that are not vendored in this repo.
#   SPM12 r6906 (public tag; identical to the version used for the paper).
# Usage: ./get_deps.sh [DEPS_DIR]   (default: <repo>/deps)
# Afterwards: export SPM_DIR=<DEPS_DIR>/spm12
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEPS="${1:-${DEPS_DIR:-$REPO/deps}}"
mkdir -p "$DEPS"
SPM_URL="https://github.com/spm/spm12/archive/refs/tags/r6906.tar.gz"
SPM_SHA256="${SPM_SHA256:-780461fd7f233c1b910318de94fe6cb6277e274ada81e3fd943b27d5083ef89f}"
TGZ="$DEPS/spm12-r6906.tar.gz"
if [ ! -f "$DEPS/spm12/spm.m" ]; then
  [ -f "$TGZ" ] || curl -fL --retry 3 -o "$TGZ" "$SPM_URL"
  sum=$(sha256sum "$TGZ" | cut -d' ' -f1)
  echo "spm12-r6906.tar.gz sha256=$sum"
  if [ -n "$SPM_SHA256" ] && [ "$sum" != "$SPM_SHA256" ]; then echo "SHA256 mismatch" >&2; exit 1; fi
  tmp="$DEPS/.spm_extract.$$"; mkdir -p "$tmp"
  tar -xzf "$TGZ" -C "$tmp"
  rm -rf "$DEPS/spm12"; mv "$tmp"/spm12-r6906 "$DEPS/spm12"; rmdir "$tmp"
fi
grep -m1 "Version" "$DEPS/spm12/Contents.m"
echo "SPM_DIR=$DEPS/spm12"
