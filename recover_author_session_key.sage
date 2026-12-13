"""Recover the public-artifact session key without a public or secret key."""

from sage.all import *
import hashlib
import sys


PARAMETERS = {
    1: {"a": 430, "f": 533, "target_bits": 128},
    3: {"a": 600, "f": 1248, "target_bits": 192},
    5: {"a": 740, "f": 1065, "target_bits": 256},
}

if len(sys.argv) != 2 or int(sys.argv[1]) not in PARAMETERS:
    raise SystemExit("usage: sage recover_author_session_key.sage 1|3|5")

level = int(sys.argv[1])
params = PARAMETERS[level]
p = 2 ** params["a"] * params["f"] - 1
Fp2 = GF(p**2, "i", modulus=[1, 0, 1])
R = PolynomialRing(Fp2, "x")
x = R.gen()
i = Fp2.gen()

u = (x**2 + x + i).monic()
v = 2 * x + 3
raw = str(u.coefficients(sparse=False)) + str(v.coefficients(sparse=False))
digest = hashlib.sha512(raw.encode()) if level >= 3 else hashlib.sha256(raw.encode())
for _ in range(1000):
    digest.update(digest.digest())

key = int(digest.hexdigest(), 16) & ((1 << params["target_bits"]) - 1)
print(format(key, f"0{params['target_bits'] // 4}x"))
