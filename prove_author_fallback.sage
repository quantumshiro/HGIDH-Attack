"""Machine-check the universal fallback mechanism in the public HGIDH artifact.

Usage:
    sage prove_author_fallback.sage /path/to/HGIDH_decompiled.py
"""

from sage.all import *
import ast
import hashlib
import importlib.util
import os
import sys


EXPECTED_SOURCE_SHA256 = (
    "3df0f0214053acc157b5b5ca4ff6b9e8305112ebc3875f1b980a8818dd1421b4"
)

if len(sys.argv) != 2:
    raise SystemExit(
        "usage: sage prove_author_fallback.sage /path/to/HGIDH_decompiled.py"
    )

source_path = os.path.abspath(sys.argv[1])
source_bytes = open(source_path, "rb").read()
assert hashlib.sha256(source_bytes).hexdigest() == EXPECTED_SOURCE_SHA256
source = source_bytes.decode("utf-8")
tree = ast.parse(source)


def named_function(name):
    matches = [
        node
        for node in ast.walk(tree)
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))
        and node.name == name
    ]
    assert len(matches) == 1, (name, len(matches))
    return matches[0]


def assignment_uses_operator(function, target_name, operator_type):
    for node in ast.walk(function):
        if not isinstance(node, ast.Assign):
            continue
        if not any(
            isinstance(target, ast.Name) and target.id == target_name
            for target in node.targets
        ):
            continue
        if isinstance(node.value, ast.BinOp) and isinstance(
            node.value.op, operator_type
        ):
            return True
    return False


def catches_exception(function):
    return any(
        isinstance(node, ast.ExceptHandler)
        and isinstance(node.type, ast.Name)
        and node.type.id == "Exception"
        for node in ast.walk(function)
    )


affine_add_node = named_function("affine_add")
affine_dbl_node = named_function("affine_dbl")
isogeny_node = named_function("isogeny")

assert assignment_uses_operator(affine_add_node, "u3", ast.Div)
assert assignment_uses_operator(affine_add_node, "v3", ast.Mod)
assert catches_exception(affine_add_node)
assert assignment_uses_operator(affine_dbl_node, "u2", ast.Div)
assert assignment_uses_operator(affine_dbl_node, "v2", ast.Mod)
assert catches_exception(affine_dbl_node)
assert any(
    isinstance(node, ast.Call)
    and isinstance(node.func, ast.Name)
    and node.func.id == "affine_add"
    for node in ast.walk(isogeny_node)
)

spec = importlib.util.spec_from_file_location("author_hgidh", source_path)
author_hgidh = importlib.util.module_from_spec(spec)
spec.loader.exec_module(author_hgidh)
for name, value in list(globals().items()):
    if not name.startswith("_"):
        author_hgidh.__dict__.setdefault(name, value)


def fallback_for(R):
    x = R.gen()
    i = R.base_ring().gen()
    return (((x**2 + x + i).monic()), 2 * x + 3)


for p in (7, 11, 19):
    Fp2 = GF(p**2, "i", modulus=[1, 0, 1])
    R = PolynomialRing(Fp2, "x")
    x = R.gen()
    h = x**6 + Fp2.gen() * x**4 + x**2 + 1

    # Sage's `/` on polynomial-ring elements enters Frac(R), even for an
    # exact division by the constant polynomial 1.  Remainder on Frac(R)
    # is unsupported.  These are the two implementation facts used below.
    quotient = (x**2 + 1) / (R.one() ** 2)
    assert quotient.parent() == R.fraction_field()
    try:
        _ = quotient % quotient
    except TypeError:
        pass
    else:
        raise AssertionError("fraction-field remainder unexpectedly succeeded")

    expected = fallback_for(R)
    divisors = [
        (R.one(), R.zero()),
        (x + 1, Fp2(2)),
        (x**2 + x + 2, x + 3),
        (x**2 + Fp2.gen(), Fp2.gen() * x + 1),
    ]
    for D in divisors:
        assert author_hgidh.affine_dbl(h, D) == expected
    for D1 in divisors:
        for D2 in divisors:
            assert author_hgidh.affine_add(h, D1, D2) == expected

print("AUTHOR_UNIVERSAL_FALLBACK_PROOF_OK")
