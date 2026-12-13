"""Audit the public author-organization HGIDH bytecode artifact.

Usage:
    sage author_reference_interop.sage /path/to/HGIDH_decompiled.py [1|3|5|all]

The source module is recovered from the public CPython 3.12 bytecode by
prepare_author_reference.sh.  This audit does not copy the recovered source
into the repository.  It injects Sage's global names because the bytecode was
originally executed from a Sage environment.
"""

from sage.all import *
from itertools import product
import hashlib
import importlib.util
import json
import os
import sys


if len(sys.argv) < 2:
    raise SystemExit(
        "usage: sage author_reference_interop.sage "
        "/path/to/HGIDH_decompiled.py [1|3|5|all]"
    )

source_path = os.path.abspath(sys.argv[1])
selection = sys.argv[2] if len(sys.argv) > 2 else "all"
levels = (1, 3, 5) if selection == "all" else (int(selection),)

spec = importlib.util.spec_from_file_location("author_hgidh", source_path)
author_hgidh = importlib.util.module_from_spec(spec)
spec.loader.exec_module(author_hgidh)

# The compiled module expects Sage's preparser/global namespace.  Add only
# names that the module did not itself define.
for name, value in list(globals().items()):
    if not name.startswith("_"):
        author_hgidh.__dict__.setdefault(name, value)


def audit_level(level):
    set_random_seed(20261213)
    protocol = author_hgidh.HyperellipticIsogenyKEX(level)
    D = 2 ** protocol.a
    half = 2 ** (protocol.a - 1)
    lower = 2 ** (protocol.a - 2)

    def secret_for_bits(bits, bump=0):
        return tuple(lower + int(bit) + 2 * bump for bit in bits)

    basis_time_total = 0.0
    valid = []
    for basis_try in range(1, 101):
        try:
            base_points, basis_time = protocol.generate_base_points()
        except (ValueError, ArithmeticError):
            continue
        basis_time_total += float(basis_time)
        P1, Q1, P2, Q2 = base_points

        def public_from_secret(secret):
            s1, s2, s3, s4 = secret
            R1 = s1 * P1 + s2 * Q1
            R2 = s3 * P2 + s4 * Q2
            h, iso, parameters = author_hgidh.FromProdToJac(
                half * R1, half * Q1, half * R2, half * P2
            )
            public = {
                "curve": h,
                "P": iso((P1, P2)),
                "Q": iso((Q1, Q2)),
            }
            return public, (h, iso, parameters)

        valid = []
        for bits in product((0, 1), repeat=4):
            try:
                public, auxiliary = public_from_secret(secret_for_bits(bits))
                valid.append((bits, public, auxiliary))
            except (ValueError, ZeroDivisionError, ArithmeticError):
                pass
        if valid:
            break

    if not valid:
        raise RuntimeError("No usable parity class after 100 basis attempts")

    bits_a, public_a, auxiliary_a = valid[0]
    bits_b, _, _ = valid[-1]
    secret_a = secret_for_bits(bits_a)
    secret_b = secret_for_bits(bits_b, bump=2)
    secret_a_alt = secret_for_bits(bits_a, bump=1)
    public_b, auxiliary_b = public_from_secret(secret_b)
    public_a_alt, _ = public_from_secret(secret_a_alt)

    shared_a, _ = protocol.compute_shared_secret(
        secret_a, public_b, base_points, auxiliary_b
    )
    shared_b, _ = protocol.compute_shared_secret(
        secret_b, public_a, base_points, auxiliary_a
    )
    shared_a_alt, _ = protocol.compute_shared_secret(
        secret_a_alt, public_b, base_points, auxiliary_b
    )

    u_p, v_p = public_a["P"]
    u_q, v_q = public_a["Q"]
    public_p_valid = ((v_p**2 - public_a["curve"]) % u_p) == 0
    public_q_valid = ((v_q**2 - public_a["curve"]) % u_q) == 0

    shared_divisor = auxiliary_b[1](
        (
            secret_a[0] * P1 + secret_a[1] * Q1,
            secret_a[2] * P2 + secret_a[3] * Q2,
        )
    )
    u_shared, v_shared = shared_divisor
    raw = str(u_shared.coefficients(sparse=False)) + str(
        v_shared.coefficients(sparse=False)
    )
    digest = (
        hashlib.sha512(raw.encode())
        if level >= 3
        else hashlib.sha256(raw.encode())
    )
    for _ in range(1000):
        digest.update(digest.digest())
    predicted = int(digest.hexdigest(), 16) & ((1 << protocol.target_bits) - 1)

    matching_parities = [
        list(bits) for bits, public, _ in valid if public == public_a
    ]
    kernel_inputs = (
        half * (secret_a[0] * P1 + secret_a[1] * Q1),
        half * Q1,
        half * (secret_a[2] * P2 + secret_a[3] * Q2),
        half * P2,
    )

    return {
        "level": level,
        "a": int(protocol.a),
        "declared_prime_bits": int(protocol.bits),
        "actual_prime_bits": int(protocol.p.bit_length()),
        "cofactor": int((protocol.p + 1) // D),
        "basis_attempts": basis_try,
        "basis_reported_seconds": float(basis_time_total),
        "valid_parity_classes": [list(bits) for bits, _, _ in valid],
        "same_public_matching_parities": matching_parities,
        "kernel_inputs_are_2_torsion": all((2 * point).is_zero() for point in kernel_inputs),
        "public_P_equals_Q": bool(public_a["P"] == public_a["Q"]),
        "public_P_valid_mumford": bool(public_p_valid),
        "public_Q_valid_mumford": bool(public_q_valid),
        "public_P": str(public_a["P"]),
        "public_Q": str(public_a["Q"]),
        "shared_divisor": str(shared_divisor),
        "same_parity_alt_same_public": bool(public_a_alt == public_a),
        "same_public_alt_shared_equal": bool(shared_a_alt == shared_a),
        "honest_shared_equal": bool(shared_a == shared_b),
        "recovered_without_public_key": bool(predicted == shared_a),
        "recovered_session_key_hex": format(
            int(predicted), f"0{protocol.target_bits // 4}x"
        ),
    }


report = {
    "decompiled_source_sha256": hashlib.sha256(
        open(source_path, "rb").read()
    ).hexdigest(),
    "levels": [audit_level(level) for level in levels],
}
print("AUTHOR_INTEROP_JSON_BEGIN")
print(
    json.dumps(
        report,
        indent=2,
        sort_keys=True,
        default=lambda value: int(value)
        if value in ZZ
        else float(value),
    )
)
print("AUTHOR_INTEROP_JSON_END")
