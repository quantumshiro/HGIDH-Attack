#!/usr/bin/env python3
"""Check the committed author-artifact audit certificate."""

import json
from pathlib import Path


data = json.loads(Path("author_reference_interop_results.json").read_text())
artifact = data["artifact"]
assert artifact["archive_sha256"] == (
    "741d75bdf0bbff0dc47b165ef448b2a288bd86c3cfafa40d6d2fe22ff9a41ade"
)
assert artifact["pyc_sha256"] == (
    "78e429c9e51b8ddd1c9399882921701b72b34a8f893f01eb0a0a8181dd84e353"
)
assert artifact["universal_fallback_proven"] is True

expected = {
    1: (430, 434, 440, 533, "5ce0763edda98847f51af9a0ade03f20"),
    3: (
        600,
        610,
        611,
        1248,
        "96d88b7587b656a219a9d4e3fa38b8761d85d654a905e443",
    ),
    5: (
        740,
        751,
        751,
        1065,
        "f82e10011677c19896d88b7587b656a219a9d4e3fa38b8761d85d654a905e443",
    ),
}

assert {row["level"] for row in data["levels"]} == set(expected)
for row in data["levels"]:
    level = row["level"]
    a, declared, actual, cofactor, session_key = expected[level]
    assert (row["a"], row["declared_prime_bits"]) == (a, declared)
    assert (row["actual_prime_bits"], row["cofactor"]) == (actual, cofactor)
    assert row["kernel_inputs_are_2_torsion"] is True
    assert row["public_P_equals_Q"] is True
    assert row["public_P_valid_mumford"] is False
    assert row["public_Q_valid_mumford"] is False
    assert row["same_parity_alt_same_public"] is True
    assert row["honest_shared_equal"] is True
    assert row["recovered_without_public_key"] is True
    assert row["recovered_session_key_hex"] == session_key

print("AUTHOR_INTEROP_RESULT_CERTIFICATE_OK")
