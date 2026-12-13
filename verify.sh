#!/bin/sh
set -eu
cd "$(dirname "$0")"
sh prepare_avisogenies.sh
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT

if [ -n "${CRYPTOVERIF_BIN:-}" ]; then
    cryptoverif_bin=$CRYPTOVERIF_BIN
elif [ -x vendor/CryptoVerif/cryptoverif ]; then
    cryptoverif_bin=vendor/CryptoVerif/cryptoverif
else
    cryptoverif_bin=$(command -v cryptoverif || true)
fi
if [ -z "$cryptoverif_bin" ]; then
    echo "CryptoVerif not found; set CRYPTOVERIF_BIN" >&2
    exit 1
fi

lean +leanprover/lean4:v4.33.0 -o "$out/Validation.olean" Validation.lean
LEAN_PATH="$out" lean +leanprover/lean4:v4.33.0 LiftTree.lean
lean +leanprover/lean4:v4.33.0 DualKernelRecovery.lean
"$cryptoverif_bin" hgidh_key_recovery.cv \
    > "$out/cryptoverif-key-recovery.txt"
rg -Fq 'Replaced exchange(recover(alice_public), bob_public) with exchange(alice_secret, bob_public)' \
    "$out/cryptoverif-key-recovery.txt"
rg -q '^RESULT Could not prove secrecy of honest_session_key' \
    "$out/cryptoverif-key-recovery.txt"
python3 enumerate_validation.py > "$out/counts.csv"
diff -u counts.csv "$out/counts.csv"
python3 check_lifts.py
python3 degree_bound_audit.py > "$out/degree-bound-audit.txt"
rg -q '^DEGREE_BOUND_SOURCE_AUDIT_OK$' "$out/degree-bound-audit.txt"
python3 check_author_interop_results.py > "$out/author-interop-certificate.txt"
rg -q '^AUTHOR_INTEROP_RESULT_CERTIFICATE_OK$' \
    "$out/author-interop-certificate.txt"
env DOT_SAGE="$out/sage-cache" sage test_hgidh_wire.sage \
    > "$out/wire-profile-tests.txt"
rg -q '^HGIDH_WIRE_PROFILE_TESTS_OK$' "$out/wire-profile-tests.txt"
rg -q '^negative tests: 55$' "$out/wire-profile-tests.txt"
python3 check_hgidh_wire_kat.py > "$out/wire-kat-check.txt"
rg -q '^HGIDH_WIRE_KAT_INDEPENDENT_CHECK_OK$' "$out/wire-kat-check.txt"
for level in 1 3 5; do
    env DOT_SAGE="$out/sage-cache" sage recover_author_session_key.sage "$level" \
        > "$out/author-session-key-$level.txt"
done
rg -q '^5ce0763edda98847f51af9a0ade03f20$' \
    "$out/author-session-key-1.txt"
rg -q '^96d88b7587b656a219a9d4e3fa38b8761d85d654a905e443$' \
    "$out/author-session-key-3.txt"
rg -q '^f82e10011677c19896d88b7587b656a219a9d4e3fa38b8761d85d654a905e443$' \
    "$out/author-session-key-5.txt"
if [ -n "${HGIDH_AUTHOR_SOURCE:-}" ]; then
    env DOT_SAGE="$out/sage-cache" sage prove_author_fallback.sage \
        "$HGIDH_AUTHOR_SOURCE" > "$out/author-fallback-proof.txt"
    rg -q '^AUTHOR_UNIVERSAL_FALLBACK_PROOF_OK$' \
        "$out/author-fallback-proof.txt"
fi
env DOT_SAGE="$out/sage-cache" sage audit_official_parameters.sage > "$out/parameter-audit.txt"
rg -q '^OFFICIAL_PARAMETER_AUDIT_OK$' "$out/parameter-audit.txt"
env DOT_SAGE="$out/sage-cache" sage uniform_mumford_sampler.sage > "$out/uniform-sampler.txt"
rg -q '^UNIFORM_MUMFORD_SAMPLER_OK$' "$out/uniform-sampler.txt"
env DOT_SAGE="$out/sage-cache" sage odd_degree_normalization.sage > "$out/odd-normalization.txt"
rg -q '^ODD_DEGREE_NORMALIZATION_OK$' "$out/odd-normalization.txt"
env DOT_SAGE="$out/sage-cache" sage jacobian_product_involution.sage > "$out/involution-splitting.txt"
rg -q '^JACOBIAN_PRODUCT_INVOLUTION_OK$' "$out/involution-splitting.txt"
env DOT_SAGE="$out/sage-cache" sage product_local_quotient.sage > "$out/product-quotient.txt"
rg -q '^PRODUCT_LOCAL_QUOTIENT_OK$' "$out/product-quotient.txt"
env DOT_SAGE="$out/sage-cache" sage mixed_ppas_chain.sage > "$out/mixed-chain.txt"
rg -q '^MIXED_PPAS_CHAIN_OK$' "$out/mixed-chain.txt"
env DOT_SAGE="$out/sage-cache" \
    PYTHONPATH=vendor/avisogenies-sage \
    sage theta_level4_fallback.sage > "$out/theta-level4-fallback.txt"
rg -q '^LEVEL4_THETA_FALLBACK_OK$' "$out/theta-level4-fallback.txt"
env DOT_SAGE="$out/sage-cache" sage search_intermediate_product_kernel.sage \
    > "$out/single-power-kernel.txt"
rg -q '^SINGLE_POWER_KERNEL_INTERMEDIATE_PRODUCT_OK$' \
    "$out/single-power-kernel.txt"
rg -q '^state kinds: Product -> Jacobian -> Jacobian -> Product -> Jacobian$' \
    "$out/single-power-kernel.txt"
sh crosscheck_independent.sh > "$out/theta-crosscheck.txt"
rg -q '^THETA_MUMFORD_CROSSCHECK_OK$' "$out/theta-crosscheck.txt"
env DOT_SAGE="$out/sage-cache" sage toy_hgidh_recovery.sage > "$out/recovery.txt"
rg -q '^RECOVERY_OK$' "$out/recovery.txt"
sed -n '1,40p' "$out/recovery.txt"
env DOT_SAGE="$out/sage-cache" sage toy_hgidh_recovery.sage --attack-only > "$out/attack-only.txt"
rg -q '^RECOVERY_OK$' "$out/attack-only.txt"
if rg -q '^secret matrix' "$out/attack-only.txt"; then
    exit 1
fi
env DOT_SAGE="$out/sage-cache" sage toy_hgidh_recovery_n4.sage > "$out/recovery-n4.txt"
rg -q '^RECOVERY_N4_OK$' "$out/recovery-n4.txt"
sed -n '1,40p' "$out/recovery-n4.txt"
env DOT_SAGE="$out/sage-cache" sage toy_hgidh_recovery_n4.sage --attack-only > "$out/attack-only-n4.txt"
rg -q '^RECOVERY_N4_OK$' "$out/attack-only-n4.txt"
if rg -q '^secret matrix' "$out/attack-only-n4.txt"; then
    exit 1
fi
env DOT_SAGE="$out/sage-cache" sage hgidh_official_scale.sage --level toy --samples 8 > "$out/official-toy.txt"
rg -q '^RECOVERY_LEVEL_toy_OK$' "$out/official-toy.txt"
rg -q '"secret_in_list": true' "$out/official-toy.txt"
env DOT_SAGE="$out/sage-cache" sage hgidh_official_scale.sage \
    --level toy --samples 8 --secret-profile random --exhaustive \
    > "$out/random-key-recovery-toy.txt"
rg -q '^EXHAUSTIVE_CANDIDATE_CHECK_OK$' "$out/random-key-recovery-toy.txt"
rg -q '"public_match_count": 1' "$out/random-key-recovery-toy.txt"
rg -q '"secret_recovered": true' "$out/random-key-recovery-toy.txt"
