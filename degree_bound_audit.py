"""Mechanical companion to the exceptional-locus degree certificate.

This is not a computer-algebra proof of the rational-map degrees.  It guards
the finite straight-line-program assumption used in LEMMA2_COMPLEXITY.md: no
individual implemented helper may silently grow beyond the conservative
per-helper budget without making the regression suite fail.
"""

import ast
from pathlib import Path


ROOT = Path(__file__).resolve().parent
FILES = [
    ROOT / "odd_degree_normalization.sage",
    ROOT / "toy_hgidh_recovery_n4.sage",
    ROOT / "jacobian_product_involution.sage",
    ROOT / "product_local_quotient.sage",
    ROOT / "vendor/FESTA-SageMath/richelot_isogenies/divisor_arithmetic.py",
    ROOT / "vendor/FESTA-SageMath/richelot_isogenies/richelot_isogenies.py",
]

# A local evaluation path uses at most three nontrivial helpers.  The paper
# certificate grants 512 point-dependent arithmetic steps, so 160 syntax-level
# binary operations per helper leaves room for wrapper/coercion operations.
PER_HELPER_BINOP_BUDGET = 160


def own_nodes(function):
    """Yield nodes in one function, excluding nested function definitions."""
    stack = list(function.body)
    while stack:
        node = stack.pop()
        yield node
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)):
            continue
        stack.extend(ast.iter_child_nodes(node))


maximum = (0, "", "")
for filename in FILES:
    tree = ast.parse(filename.read_text(), filename=str(filename))
    for node in ast.walk(tree):
        if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        count = sum(isinstance(item, ast.BinOp) for item in own_nodes(node))
        if count > maximum[0]:
            maximum = count, filename.name, node.name
        if count > PER_HELPER_BINOP_BUDGET:
            raise AssertionError(
                f"{filename.name}:{node.name} has {count} binary operations")

print(
    f"maximum helper binops: {maximum[0]} "
    f"({maximum[1]}:{maximum[2]})")
print("DEGREE_BOUND_SOURCE_AUDIT_OK")
