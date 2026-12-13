"""Round-trip, validation, and negative tests for the HGIDH wire profile."""

from sage.all import GF, PolynomialRing

import hgidh_wire as wire


def fixture(level):
    field = wire.field_for(level)
    ring = PolynomialRing(field, "x")
    x = ring.gen()
    h = x**5 + 2 * x + 1
    D_P = (x, ring(1))
    D_Q = (x - 1, ring(2))
    shared = (x * (x - 1), x + 1)
    assert h.is_squarefree()
    for divisor in (D_P, D_Q, shared):
        wire.validate_mumford(h, divisor)
    return h, D_P, D_Q, shared


def expect_failure(function, *args):
    try:
        function(*args)
    except (wire.DecodeError, wire.ValidationError):
        return
    raise AssertionError("malformed encoding was accepted")


negative_tests = 0
for level in (1, 3, 5):
    params = wire.parameter_set(level)
    width = params.limb_bytes
    h, D_P, D_Q, shared = fixture(level)
    encoded = wire.encode_public_key(level, h, D_P, D_Q)
    assert len(encoded) == wire.public_key_size(level)
    decoded_level, decoded_h, decoded_P, decoded_Q = wire.decode_public_key(encoded)
    assert decoded_level == level
    assert decoded_h == h
    assert decoded_P == D_P
    assert decoded_Q == D_Q
    assert wire.encode_public_key(decoded_level, decoded_h, decoded_P, decoded_Q) == encoded

    shared_input = wire.encode_shared_input(level, h, shared)
    assert len(shared_input) == wire.shared_input_size(level)
    shared_level, decoded_shared = wire.decode_shared_input(shared_input, h)
    assert shared_level == level
    assert decoded_shared == shared
    assert wire.encode_shared_input(level, h, decoded_shared) == shared_input
    assert wire.derive_shared_key(level, h, shared) == wire.derive_shared_key(
        level, h, decoded_shared
    )

    malformed = []
    malformed.append(encoded[:-1])
    malformed.append(encoded + b"\x00")

    candidate = bytearray(encoded)
    candidate[0] = (candidate[0] + 1) % 256
    malformed.append(bytes(candidate))

    candidate = bytearray(encoded)
    candidate[4] = 2
    malformed.append(bytes(candidate))

    candidate = bytearray(encoded)
    candidate[5] = 2
    malformed.append(bytes(candidate))

    candidate = bytearray(encoded)
    candidate[6] = 1
    malformed.append(bytes(candidate))

    candidate = bytearray(encoded)
    candidate[7] = 6
    malformed.append(bytes(candidate))

    # A field coefficient equal to p is outside the canonical range [0,p).
    candidate = bytearray(encoded)
    candidate[8 : 8 + width] = int(params.p).to_bytes(width, "big")
    malformed.append(bytes(candidate))

    # h=x^5 is singular: clear h_0 and h_1 but retain h_5=1.
    candidate = bytearray(encoded)
    candidate[8 : 8 + 4 * width] = bytes(4 * width)
    malformed.append(bytes(candidate))

    divisor_size = 1 + 8 * width
    D_P_offset = 8 + 14 * width
    D_Q_offset = D_P_offset + divisor_size

    # Degree-one u_1 is padding and must be zero.
    candidate = bytearray(encoded)
    candidate[D_P_offset + 1 + 4 * width - 1] = 1
    malformed.append(bytes(candidate))

    # Change v(0)=1 to v(0)=2, violating v^2=h mod x.
    candidate = bytearray(encoded)
    v0_offset = D_P_offset + 1 + 4 * width
    candidate[v0_offset : v0_offset + width] = (2).to_bytes(width, "big")
    malformed.append(bytes(candidate))

    # Identity and duplicate generators are rejected at the public-key layer.
    candidate = bytearray(encoded)
    candidate[D_P_offset : D_P_offset + divisor_size] = bytes(divisor_size)
    malformed.append(bytes(candidate))

    candidate = bytearray(encoded)
    candidate[D_Q_offset : D_Q_offset + divisor_size] = candidate[
        D_P_offset : D_P_offset + divisor_size
    ]
    malformed.append(bytes(candidate))

    for malformed_index, candidate in enumerate(malformed):
        try:
            wire.decode_public_key(candidate)
        except (wire.DecodeError, wire.ValidationError):
            negative_tests += 1
        else:
            raise AssertionError(
                f"malformed public key accepted: level={level}, index={malformed_index}"
            )

    shared_malformed = []
    shared_malformed.append(shared_input[:-1])
    shared_malformed.append(shared_input + b"\x00")
    candidate = bytearray(shared_input)
    candidate[6] = 1
    shared_malformed.append(bytes(candidate))
    candidate = bytearray(shared_input)
    candidate[7] = 1
    shared_malformed.append(bytes(candidate))
    candidate = bytearray(shared_input)
    shared_v0_offset = 8 + 1 + 4 * width
    candidate[shared_v0_offset : shared_v0_offset + width] = (3).to_bytes(
        width, "big"
    )
    shared_malformed.append(bytes(candidate))
    for candidate in shared_malformed:
        expect_failure(wire.decode_shared_input, candidate, h)
        negative_tests += 1


# Exact-order and mod-2 independence have a separate semantic validator.
small_field = GF(11)
small_ring = PolynomialRing(small_field, "t")
t = small_ring.gen()
small_h = t * (t - 1) * (t - 2) * (t - 3) * (t - 4)
small_P = (t * (t - 1), small_ring.zero())
small_Q = ((t - 2) * (t - 3), small_ring.zero())
assert wire.validate_torsion_basis(small_h, small_P, small_Q, 2)
expect_failure(wire.validate_torsion_basis, small_h, small_P, small_P, 2)
negative_tests += 1

assert negative_tests == 55
print("HGIDH_WIRE_PROFILE_TESTS_OK")
print("negative tests:", negative_tests)
