#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT

for level in I III V; do
    env DOT_SAGE="$out/sage-cache" sage hgidh_official_scale.sage \
        --level "$level" --samples 8 --secret-profile random --exhaustive \
        > "$out/key-recovery-$level.txt"
    rg -q '^EXHAUSTIVE_CANDIDATE_CHECK_OK$' "$out/key-recovery-$level.txt"
    rg -q '"public_match_count": 1' "$out/key-recovery-$level.txt"
    rg -q '"secret_recovered": true' "$out/key-recovery-$level.txt"
    tail -n 2 "$out/key-recovery-$level.txt"
done

echo FULL_KEY_RECOVERY_VERIFICATION_OK
