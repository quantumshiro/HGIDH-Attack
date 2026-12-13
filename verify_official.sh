#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT

env DOT_SAGE="$out/sage-cache" sage audit_official_parameters.sage \
    > "$out/parameter-audit.txt"
rg -q '^OFFICIAL_PARAMETER_AUDIT_OK$' "$out/parameter-audit.txt"

for level in I III V; do
    env DOT_SAGE="$out/sage-cache" sage hgidh_official_scale.sage \
        --level "$level" --samples 8 > "$out/level-$level.txt"
    rg -q "^RECOVERY_LEVEL_${level}_OK$" "$out/level-$level.txt"
    rg -q '"secret_in_list": true' "$out/level-$level.txt"
    tail -n 2 "$out/level-$level.txt"
done

echo OFFICIAL_SCALE_VERIFICATION_OK
