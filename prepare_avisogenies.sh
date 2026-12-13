#!/bin/sh
set -eu
cd "$(dirname "$0")"

submodule=vendor/avisogenies-sage
patch_file=../../patches/avisogenies-sage.patch

if [ ! -d "$submodule/.git" ] && [ ! -f "$submodule/.git" ]; then
    echo "missing AVIsogenies submodule; run git submodule update --init" >&2
    exit 1
fi

if git -C "$submodule" apply --reverse --check "$patch_file" 2>/dev/null; then
    exit 0
fi
if git -C "$submodule" apply --check "$patch_file"; then
    git -C "$submodule" apply "$patch_file"
    exit 0
fi

echo "AVIsogenies tree is neither pristine nor patched as expected" >&2
exit 1
