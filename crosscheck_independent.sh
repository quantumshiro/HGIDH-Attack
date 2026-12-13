#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
env DOT_SAGE="$out/mumford-cache" sage crosscheck_mumford.sage > "$out/mumford.txt"
env DOT_SAGE="$out/theta-cache" sage crosscheck_theta.sage > "$out/theta.txt"
sed -n 's/^J=//p' "$out/mumford.txt" > "$out/mumford-j.txt"
sed -n 's/^J=//p' "$out/theta.txt" > "$out/theta-j.txt"
diff -u "$out/mumford-j.txt" "$out/theta-j.txt"
rg -q '^KERNEL_KILLED=true$' "$out/mumford.txt"
rg -q '^KERNEL_KILLED=true$' "$out/theta.txt"
cat "$out/mumford.txt"
cat "$out/theta.txt"
echo THETA_MUMFORD_CROSSCHECK_OK
