"""Find and certify one power kernel whose chain splits in the middle.

Unlike ``mixed_ppas_chain.self_test``'s deliberately selected local kernels,
this program chooses a *single* maximal isotropic subgroup of order 2^(2e)
in an elliptic product and lets the dispatcher push that subgroup through the
whole chain.  A successful fixture must enter a Product state at a strict
intermediate index and subsequently leave it again.
"""

import argparse
from itertools import product
from pathlib import Path

from sage.all import (
    GF, ZZ, EllipticCurve, Integers, Matrix, PolynomialRing, set_random_seed)


ROOT = Path(__file__).resolve().parent
MIXED_CHAIN_LIBRARY_MODE = True
load(str(ROOT / "mixed_ppas_chain.sage"))


def anti_symplectic_matrices(modulus):
    """Enumerate 2x2 matrices with determinant -1 over Z/modulus."""
    ring = Integers(modulus)
    for entries in product(range(modulus), repeat=4):
        matrix = Matrix(ring, 2, 2, entries)
        if matrix.det() == ring(-1):
            yield matrix


def fixture(exponent=4):
    # p+1=48 contains 2^4 and Frobenius is [-p] on this supersingular
    # j=1728 curve over F_(p^2).  The second model is deliberately changed.
    set_random_seed(20261212)
    p = 47
    prime_field = GF(p)
    polynomial_ring = PolynomialRing(prime_field, "T")
    T = polynomial_ring.gen()
    field = GF(p**2, name="i", modulus=T**2+1)
    E1 = EllipticCurve(field, [0, 0, 0, 1, 0])
    E2 = EllipticCurve(field, [0, 3, 0, 4, 2])
    E1.set_order((p+1)**2, num_checks=0)
    E2.set_order((p+1)**2, num_checks=0)
    cofactor = (p+1)//(2**exponent)
    P1, Q1 = _two_power_basis(E1, exponent, cofactor)
    isomorphism = E1.isomorphism_to(E2)
    return E1, E2, P1, Q1, isomorphism(P1), isomorphism(Q1)


def kernel_from_matrix(matrix, basis):
    P1, Q1, P2, Q2 = basis
    alpha_P = ZZ(matrix[0, 0])*P2+ZZ(matrix[1, 0])*Q2
    alpha_Q = ZZ(matrix[0, 1])*P2+ZZ(matrix[1, 1])*Q2
    return (P1, alpha_P), (Q1, alpha_Q)


def has_strict_intermediate_product(kinds):
    return any(
        kinds[index-1] == "Jacobian"
        and kinds[index] == "Product"
        and "Jacobian" in kinds[index+1:]
        for index in range(1, len(kinds)-1))


def search(exponent=4, limit=None):
    E1, E2, P1, Q1, P2, Q2 = fixture(exponent)
    state = ProductState((E1, E2))
    tested = 0
    failures = 0
    for matrix in anti_symplectic_matrices(2**exponent):
        tested += 1
        if limit is not None and tested > limit:
            break
        generators = kernel_from_matrix(matrix, (P1, Q1, P2, Q2))
        try:
            chain = MixedPPASChain.from_power_kernel(
                state, generators, exponent)
        except (ArithmeticError, ValueError, ZeroDivisionError):
            failures += 1
            continue
        if not has_strict_intermediate_product(chain.state_kinds):
            continue

        # Independent kernel certificate: all four subgroup elements vanish,
        # and a point outside the subgroup is evaluated consistently through
        # both the direct and translated paths.
        for left in range(2**exponent):
            for right in range(2**exponent):
                point = state.add(
                    state.scalar(left, generators[0]),
                    state.scalar(right, generators[1]))
                if not chain.current_state.is_zero(chain.evaluate(point)):
                    raise AssertionError("the advertised power kernel survived")
        witness = (P1, P2)
        direct = chain.evaluate(witness)
        translated = chain.evaluate(witness, force_translation=True)
        if direct != translated:
            raise AssertionError("translation completion changed the map")
        return matrix, chain, tested, failures
    raise ArithmeticError(
        f"no strict intermediate Product found after {tested} matrices")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--exponent", type=int, default=4)
    parser.add_argument("--limit", type=int)
    arguments = parser.parse_args()
    matrix, chain, tested, failures = search(
        arguments.exponent, arguments.limit)
    print(f"exponent: {arguments.exponent}")
    print("matrix: " + repr(matrix.list()))
    print("state kinds: " + " -> ".join(chain.state_kinds))
    print("labels: " + " | ".join(
        transition.label for transition in chain.transitions))
    print(f"matrices tested: {tested}; rejected charts: {failures}")
    print("SINGLE_POWER_KERNEL_INTERMEDIATE_PRODUCT_OK")


if __name__ == "__main__":
    main()
