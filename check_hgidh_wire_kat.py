#!/usr/bin/env python3
"""Independent stdlib-only check of the committed HGIDH wire KATs."""

import hashlib
import json
from pathlib import Path


PARAMETERS = {
    1: (430, 533, 128),
    3: (600, 1248, 192),
    5: (740, 1065, 256),
}


def limb(value, width):
    return int(value).to_bytes(width, "big")


def fp2(real, imaginary, width):
    return limb(real, width) + limb(imaginary, width)


def divisor(degree, slots, width):
    return bytes([degree]) + b"".join(fp2(a, b, width) for a, b in slots)


def expected_vectors(level):
    a, cofactor, target_bits = PARAMETERS[level]
    p = 2**a * cofactor - 1
    width = (p.bit_length() + 7) // 8
    zero = (0, 0)

    # h=x^5+2*x+1, coefficient order low to high, padded through h_6.
    curve = b"".join(
        fp2(real, 0, width) for real in (1, 2, 0, 0, 0, 1, 0)
    )
    D_P = divisor(1, ((0, 0), zero, (1, 0), zero), width)
    D_Q = divisor(1, ((p - 1, 0), zero, (2, 0), zero), width)
    public_key = b"HGPK" + bytes([1, level, 0, 5]) + curve + D_P + D_Q

    shared_divisor = divisor(
        2,
        ((0, 0), (p - 1, 0), (1, 0), (1, 0)),
        width,
    )
    shared_input = b"HGSS" + bytes([1, level, 0, 0]) + shared_divisor
    hash_function = hashlib.sha256 if level == 1 else hashlib.sha512
    state = hash_function(shared_input).digest()
    for _ in range(1000):
        state = hash_function(state).digest()
    shared_key = state[: target_bits // 8]
    return p, width, public_key, shared_input, shared_key


report = json.loads(Path("hgidh_wire_kat.json").read_text())
assert report["profile"] == "HGIDH Canonical Encoding Profile v1"
assert report["status"] == "research-side non-normative proposal"
assert {vector["level"] for vector in report["vectors"]} == set(PARAMETERS)

for vector in report["vectors"]:
    level = vector["level"]
    p, width, public_key, shared_input, shared_key = expected_vectors(level)
    assert vector["p_bits"] == p.bit_length()
    assert vector["limb_bytes"] == width
    assert vector["public_key_bytes"] == 10 + 30 * width
    assert vector["two_public_keys_bytes"] == 2 * len(public_key)
    assert vector["shared_kdf_input_bytes"] == 9 + 8 * width
    assert bytes.fromhex(vector["public_key_hex"]) == public_key
    assert bytes.fromhex(vector["shared_input_hex"]) == shared_input
    assert bytes.fromhex(vector["shared_key_hex"]) == shared_key
    assert hashlib.sha256(public_key).hexdigest() == vector["public_key_sha256"]
    assert hashlib.sha256(shared_input).hexdigest() == vector["shared_input_sha256"]

print("HGIDH_WIRE_KAT_INDEPENDENT_CHECK_OK")
