#!/usr/bin/env bash
set -euo pipefail

target="${1:-/tmp/hgidh-author-reference}"
repo_url="https://github.com/College-of-Computing/Gluing_ODH.git"
zip_sha256="741d75bdf0bbff0dc47b165ef448b2a288bd86c3cfafa40d6d2fe22ff9a41ade"
pyc_sha256="78e429c9e51b8ddd1c9399882921701b72b34a8f893f01eb0a0a8181dd84e353"

if [[ -e "$target" ]]; then
    echo "Refusing to overwrite existing target: $target" >&2
    exit 2
fi

mkdir -p "$target"
git clone --depth 1 "$repo_url" "$target/repository"

archive="$target/repository/HOGIDH_SageMath.zip"
actual_zip_sha256="$(shasum -a 256 "$archive" | awk '{print $1}')"
if [[ "$actual_zip_sha256" != "$zip_sha256" ]]; then
    echo "Archive SHA-256 mismatch: $actual_zip_sha256" >&2
    exit 3
fi

mkdir -p "$target/extracted"
unzip -q "$archive" -d "$target/extracted"
pyc="$target/extracted/HOGIDH_SageMath/__pycache__/HGIDH.cpython-312.pyc"
actual_pyc_sha256="$(shasum -a 256 "$pyc" | awk '{print $1}')"
if [[ "$actual_pyc_sha256" != "$pyc_sha256" ]]; then
    echo "HGIDH bytecode SHA-256 mismatch: $actual_pyc_sha256" >&2
    exit 4
fi

uv python install 3.12
uvx --python 3.12 pycrefine "$pyc" \
    --output "$target/HGIDH_decompiled.py" \
    --beautification-level none \
    --strict

echo "Prepared author artifact in $target"
echo "Run: DOT_SAGE=/tmp/hgidh-sage sage author_reference_interop.sage $target/HGIDH_decompiled.py all"
