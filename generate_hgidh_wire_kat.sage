"""Generate deterministic known-answer vectors for the wire profile."""

from sage.all import PolynomialRing
import hashlib
import json

import hgidh_wire as wire


vectors = []
for level in (1, 3, 5):
    field = wire.field_for(level)
    ring = PolynomialRing(field, "x")
    x = ring.gen()
    h = x**5 + 2 * x + 1
    D_P = (x, ring(1))
    D_Q = (x - 1, ring(2))
    shared = (x * (x - 1), x + 1)

    public_key = wire.encode_public_key(level, h, D_P, D_Q)
    shared_input = wire.encode_shared_input(level, h, shared)
    shared_key = wire.derive_shared_key(level, h, shared)
    decoded_level, decoded_h, decoded_P, decoded_Q = wire.decode_public_key(
        public_key
    )
    assert wire.encode_public_key(
        decoded_level, decoded_h, decoded_P, decoded_Q
    ) == public_key
    assert wire.decode_shared_input(shared_input, h) == (level, shared)

    vector = wire.size_summary(level)
    vector.update(
        {
            "curve": "y^2 = x^5 + 2*x + 1",
            "D_P": "(x,1)",
            "D_Q": "(x-1,2)",
            "shared_divisor": "(x^2-x,x+1)",
            "public_key_sha256": hashlib.sha256(public_key).hexdigest(),
            "shared_input_sha256": hashlib.sha256(shared_input).hexdigest(),
            "shared_key_hex": shared_key.hex(),
            "public_key_hex": public_key.hex(),
            "shared_input_hex": shared_input.hex(),
        }
    )
    vectors.append(vector)

report = {
    "profile": "HGIDH Canonical Encoding Profile v1",
    "status": "research-side non-normative proposal",
    "vectors": vectors,
}
print(json.dumps(report, indent=2, sort_keys=True))
