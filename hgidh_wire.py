"""HGIDH Canonical Encoding Profile v1.

This is a research-side, non-normative profile.  It is not claimed to be an
author encoding: the public artifact does not specify one.

Run this module under SageMath (``sage -python`` or from a ``.sage`` file).
"""

from dataclasses import dataclass
import hashlib

from sage.all import GF, ZZ, HyperellipticCurve, PolynomialRing


PK_MAGIC = b"HGPK"
SS_MAGIC = b"HGSS"
VERSION = 1
PK_FLAGS = 0
SS_FLAGS = 0
SS_RESERVED = 0


class DecodeError(ValueError):
    """The byte string is malformed or non-canonical."""


class ValidationError(ValueError):
    """The decoded mathematical object fails protocol validation."""


@dataclass(frozen=True)
class ParameterSet:
    level: int
    a: int
    cofactor: int
    target_bits: int

    @property
    def p(self):
        return ZZ(2) ** self.a * self.cofactor - 1

    @property
    def limb_bytes(self):
        return (int(self.p).bit_length() + 7) // 8

    @property
    def N(self):
        return ZZ(2) ** self.a


PARAMETER_SETS = {
    1: ParameterSet(1, 430, 533, 128),
    3: ParameterSet(3, 600, 1248, 192),
    5: ParameterSet(5, 740, 1065, 256),
}


def parameter_set(level):
    try:
        return PARAMETER_SETS[int(level)]
    except (KeyError, TypeError, ValueError) as error:
        raise DecodeError("unknown HGIDH parameter-set identifier") from error


def field_for(level):
    params = parameter_set(level)
    base = GF(params.p)
    ring = PolynomialRing(base, "z")
    z = ring.gen()
    return GF(params.p**2, "i", modulus=z**2 + 1)


def _require_profile_field(field, params):
    if ZZ(field.characteristic()) != params.p or field.degree() != 2:
        raise ValidationError("object is not over the profile field")
    modulus = field.modulus()
    if modulus.degree() != 2 or modulus[1] != 0 or modulus[0] != 1:
        raise ValidationError("profile requires the power basis i^2 + 1 = 0")


def _fp2_coefficients(value, params):
    field = value.parent()
    _require_profile_field(field, params)
    coefficients = list(value.polynomial())
    coefficients += [field.prime_subfield()(0)] * (2 - len(coefficients))
    if len(coefficients) != 2:
        raise ValidationError("field element does not have degree below two")
    return tuple(int(ZZ(coefficient)) for coefficient in coefficients)


def encode_fp2(value, level):
    params = parameter_set(level)
    coefficients = _fp2_coefficients(value, params)
    width = params.limb_bytes
    return b"".join(coefficient.to_bytes(width, "big") for coefficient in coefficients)


def decode_fp2(data, offset, field, level):
    params = parameter_set(level)
    _require_profile_field(field, params)
    width = params.limb_bytes
    end = offset + 2 * width
    if offset < 0 or end > len(data):
        raise DecodeError("truncated field element")
    coefficients = []
    for index in range(2):
        start = offset + index * width
        coefficient = int.from_bytes(data[start : start + width], "big")
        if coefficient >= params.p:
            raise DecodeError("non-canonical field coefficient")
        coefficients.append(coefficient)
    return field(coefficients[0]) + field(coefficients[1]) * field.gen(), end


def _coerce_mumford(ring, divisor):
    if divisor is None:
        return ring.one(), ring.zero()
    try:
        u, v = divisor
    except (TypeError, ValueError) as error:
        raise ValidationError("Mumford value must be a pair") from error
    u = ring(u)
    v = ring(v)
    if u.degree() < 0 or u.degree() > 2:
        raise ValidationError("reduced Mumford u must have degree at most two")
    if not u.is_monic():
        raise ValidationError("Mumford u must be monic")
    if v.degree() >= u.degree() and u.degree() > 0:
        raise ValidationError("Mumford v must have degree below deg(u)")
    if u.degree() == 0:
        if u != 1 or v != 0:
            raise ValidationError("identity must be encoded as (1,0)")
        return ring.one(), ring.zero()
    return u, v


def validate_mumford(h, divisor):
    ring = h.parent()
    u, v = _coerce_mumford(ring, divisor)
    if (v * v - h) % u != 0:
        raise ValidationError("Mumford congruence v^2 = h mod u failed")
    return u, v


def _divisor_size(params):
    return 1 + 8 * params.limb_bytes


def encode_divisor(h, divisor, level):
    params = parameter_set(level)
    ring = h.parent()
    _require_profile_field(ring.base_ring(), params)
    u, v = validate_mumford(h, divisor)
    degree = int(u.degree())
    zero = ring.base_ring()(0)
    if degree == 0:
        slots = (zero, zero, zero, zero)
    elif degree == 1:
        slots = (u[0], zero, v[0], zero)
    else:
        slots = (u[0], u[1], v[0], v[1])
    encoded = bytes([degree]) + b"".join(
        encode_fp2(value, level) for value in slots
    )
    assert len(encoded) == _divisor_size(params)
    return encoded


def decode_divisor(data, offset, h, level):
    params = parameter_set(level)
    ring = h.parent()
    field = ring.base_ring()
    end = offset + _divisor_size(params)
    if offset < 0 or end > len(data):
        raise DecodeError("truncated Mumford divisor")
    degree = data[offset]
    if degree not in (0, 1, 2):
        raise DecodeError("invalid Mumford degree tag")
    cursor = offset + 1
    slots = []
    for _ in range(4):
        value, cursor = decode_fp2(data, cursor, field, level)
        slots.append(value)
    u0, u1, v0, v1 = slots
    x = ring.gen()
    if degree == 0:
        if any(value != 0 for value in slots):
            raise DecodeError("identity divisor has nonzero padding")
        divisor = ring.one(), ring.zero()
    elif degree == 1:
        if u1 != 0 or v1 != 0:
            raise DecodeError("degree-one divisor has nonzero padding")
        divisor = x + u0, ring(v0)
    else:
        divisor = x**2 + u1 * x + u0, v1 * x + v0
    try:
        divisor = validate_mumford(h, divisor)
    except ValidationError as error:
        raise DecodeError(str(error)) from error
    assert cursor == end
    return divisor, end


def _validate_curve(h, level):
    params = parameter_set(level)
    ring = h.parent()
    _require_profile_field(ring.base_ring(), params)
    if h.degree() not in (5, 6):
        raise ValidationError("curve polynomial must have degree five or six")
    if not h.is_squarefree():
        raise ValidationError("curve polynomial is not squarefree")
    return ring(h)


def public_key_size(level):
    params = parameter_set(level)
    return 10 + 30 * params.limb_bytes


def shared_input_size(level):
    params = parameter_set(level)
    return 9 + 8 * params.limb_bytes


def secret_key_size(level):
    params = parameter_set(level)
    return (4 * params.a + 7) // 8


def encode_public_key(level, h, D_P, D_Q):
    params = parameter_set(level)
    h = _validate_curve(h, level)
    D_P = validate_mumford(h, D_P)
    D_Q = validate_mumford(h, D_Q)
    if D_P[0].degree() == 0 or D_Q[0].degree() == 0:
        raise ValidationError("public torsion generators must be nonidentity")
    if D_P == D_Q:
        raise ValidationError("public torsion generators must be distinct")

    field = h.base_ring()
    zero = field(0)
    coefficients = [h[index] if index <= h.degree() else zero for index in range(7)]
    header = PK_MAGIC + bytes([VERSION, params.level, PK_FLAGS, h.degree()])
    encoded = (
        header
        + b"".join(encode_fp2(value, level) for value in coefficients)
        + encode_divisor(h, D_P, level)
        + encode_divisor(h, D_Q, level)
    )
    assert len(encoded) == public_key_size(level)
    return encoded


def decode_public_key(data):
    data = bytes(data)
    if len(data) < 8:
        raise DecodeError("truncated public-key header")
    if data[:4] != PK_MAGIC:
        raise DecodeError("wrong public-key magic")
    if data[4] != VERSION:
        raise DecodeError("unsupported public-key encoding version")
    level = data[5]
    params = parameter_set(level)
    if data[6] != PK_FLAGS:
        raise DecodeError("nonzero public-key flags are not canonical")
    degree = data[7]
    if degree not in (5, 6):
        raise DecodeError("invalid curve-degree tag")
    if len(data) != public_key_size(level):
        raise DecodeError("public key has a non-canonical length")

    field = field_for(level)
    ring = PolynomialRing(field, "x")
    cursor = 8
    coefficients = []
    for _ in range(7):
        value, cursor = decode_fp2(data, cursor, field, level)
        coefficients.append(value)
    if coefficients[degree] == 0:
        raise DecodeError("curve leading coefficient is zero")
    if any(coefficients[index] != 0 for index in range(degree + 1, 7)):
        raise DecodeError("curve has nonzero coefficients above its degree tag")
    h = ring(coefficients)
    try:
        h = _validate_curve(h, level)
    except ValidationError as error:
        raise DecodeError(str(error)) from error

    D_P, cursor = decode_divisor(data, cursor, h, level)
    D_Q, cursor = decode_divisor(data, cursor, h, level)
    assert cursor == len(data)
    if D_P[0].degree() == 0 or D_Q[0].degree() == 0:
        raise DecodeError("public torsion generators must be nonidentity")
    if D_P == D_Q:
        raise DecodeError("public torsion generators are not independent")
    return level, h, D_P, D_Q


def validate_torsion_basis(h, D_P, D_Q, N):
    """Perform exact-order and 2-primary independence checks."""
    N = ZZ(N)
    if N <= 1 or not N.is_power_of(2):
        raise ValidationError("this profile expects a nontrivial power-of-two N")
    D_P = validate_mumford(h, D_P)
    D_Q = validate_mumford(h, D_Q)
    field = h.base_ring()
    group = HyperellipticCurve(h).jacobian()(field)
    P = group([D_P[0], D_P[1]])
    Q = group([D_Q[0], D_Q[1]])
    identity = group(0)
    if N * P != identity or (N // 2) * P == identity:
        raise ValidationError("D_P does not have exact order N")
    if N * Q != identity or (N // 2) * Q == identity:
        raise ValidationError("D_Q does not have exact order N")
    P2 = (N // 2) * P
    Q2 = (N // 2) * Q
    if P2 == Q2:
        raise ValidationError("D_P and D_Q are dependent modulo two")
    return True


def encode_shared_input(level, h, divisor):
    params = parameter_set(level)
    h = _validate_curve(h, level)
    header = SS_MAGIC + bytes(
        [VERSION, params.level, SS_FLAGS, SS_RESERVED]
    )
    encoded = header + encode_divisor(h, divisor, level)
    assert len(encoded) == shared_input_size(level)
    return encoded


def decode_shared_input(data, h):
    data = bytes(data)
    if len(data) < 8:
        raise DecodeError("truncated shared-input header")
    if data[:4] != SS_MAGIC:
        raise DecodeError("wrong shared-input magic")
    if data[4] != VERSION:
        raise DecodeError("unsupported shared-input encoding version")
    level = data[5]
    parameter_set(level)
    if data[6] != SS_FLAGS or data[7] != SS_RESERVED:
        raise DecodeError("shared-input flags/reserved byte must be zero")
    if len(data) != shared_input_size(level):
        raise DecodeError("shared input has a non-canonical length")
    _validate_curve(h, level)
    divisor, cursor = decode_divisor(data, 8, h, level)
    assert cursor == len(data)
    return level, divisor


def derive_shared_key(level, h, divisor):
    """Profile-v1 KDF: H(input), followed by 1000 H(state) iterations."""
    params = parameter_set(level)
    encoded = encode_shared_input(level, h, divisor)
    hash_function = hashlib.sha256 if level == 1 else hashlib.sha512
    state = hash_function(encoded).digest()
    for _ in range(1000):
        state = hash_function(state).digest()
    return state[: params.target_bits // 8]


def size_summary(level):
    params = parameter_set(level)
    return {
        "level": params.level,
        "a": params.a,
        "p_bits": int(params.p).bit_length(),
        "limb_bytes": params.limb_bytes,
        "public_key_bytes": public_key_size(level),
        "two_public_keys_bytes": 2 * public_key_size(level),
        "secret_key_bytes": secret_key_size(level),
        "shared_kdf_input_bytes": shared_input_size(level),
    }
