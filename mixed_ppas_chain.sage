"""Mixed Jacobian/product (2,2)-isogeny chain dispatcher.

The canonical point representation is:
  * JacobianState: a point on an exact degree-5 normalized Jacobian;
  * ProductState: a pair of elliptic-curve points.

Every local evaluator is completed by random translation.  Thus the local
formulas may remain rational maps on dense affine charts while the dispatcher
exposes a total Las Vegas group-homomorphism interface.
"""

import sys
from itertools import permutations
from pathlib import Path

from sage.all import (
    GF, ZZ, EllipticCurve, Matrix, PolynomialRing, Integers,
    set_random_seed)


ROOT = Path(__file__).resolve().parent
FESTA = ROOT / "vendor" / "FESTA-SageMath"
sys.path.insert(0, str(FESTA))

if "FromJacToJacSafe" not in globals():
    HGIDH_LIBRARY_MODE = True
    load(str(ROOT / "toy_hgidh_recovery_n4.sage"))
if "OddDegreeNormalization" not in globals():
    ODD_NORMALIZATION_LIBRARY_MODE = True
    load(str(ROOT / "odd_degree_normalization.sage"))
if "quotient_product_22" not in globals():
    PRODUCT_QUOTIENT_LIBRARY_MODE = True
    load(str(ROOT / "product_local_quotient.sage"))


RETRY_EXCEPTIONS = (
    ArithmeticError, ValueError, ZeroDivisionError, IndexError)


def _uniform_field_element_from_index(field, index):
    """Canonical bijection [0,#k) -> k through the power basis."""
    prime = ZZ(field.characteristic())
    coefficients = []
    remaining = ZZ(index)
    for _ in range(field.degree()):
        coefficients.append(remaining % prime)
        remaining //= prime
    if remaining != 0:
        raise ValueError("field element index is out of range")
    if field.degree() == 1:
        return field(coefficients[0])
    return field(coefficients)


def uniform_random_elliptic_point(curve):
    """Exact rejection sampler for an elliptic curve over a finite field."""
    field = curve.base_ring()
    order = ZZ(field.order())
    a1, a2, a3, a4, a6 = curve.a_invariants()
    while True:
        slot = ZZ.random_element(2*order+1)
        if slot == 0:
            return curve(0)
        slot -= 1
        x_value = _uniform_field_element_from_index(field, slot//2)
        sign = slot % 2

        linear_y = a1*x_value+a3
        rhs = (x_value**3+a2*x_value**2+a4*x_value+a6)
        discriminant = linear_y**2+4*rhs
        if not discriminant.is_square():
            continue
        square_root = discriminant.sqrt()
        if square_root == 0 and sign == 1:
            continue
        if sign == 1:
            square_root = -square_root
        y_value = (square_root-linear_y)/2
        return curve(x_value, y_value)


class JacobianState:
    kind = "Jacobian"

    def __init__(self, h):
        self.h = h
        self.field = h.base_ring()
        self.normalization = OddDegreeNormalization(h)
        self.group = self.normalization.target_group

    def zero(self):
        return self.group(0)

    def coerce(self, point):
        return self.group(point)

    def from_raw(self, divisor):
        return self.normalization.to_odd(divisor)

    def to_raw(self, point):
        return self.normalization.from_odd(self.coerce(point))

    def add(self, left, right):
        return self.coerce(left)+self.coerce(right)

    def sub(self, left, right):
        return self.coerce(left)-self.coerce(right)

    def scalar(self, scalar, point):
        return ZZ(scalar)*self.coerce(point)

    def is_zero(self, point):
        return self.coerce(point) == self.zero()

    def random_point(self):
        return self.normalization.uniform_random_point()

    def descriptor(self):
        return f"Jacobian(deg={self.h.degree()})"


class ProductState:
    kind = "Product"

    def __init__(self, curves):
        self.curves = tuple(curves)
        if len(self.curves) != 2:
            raise ValueError("a product state needs two elliptic curves")
        if self.curves[0].base_ring() != self.curves[1].base_ring():
            raise ValueError("product factors must have the same base field")
        self.field = self.curves[0].base_ring()

    def zero(self):
        return self.curves[0](0), self.curves[1](0)

    def coerce(self, point):
        return self.curves[0](point[0]), self.curves[1](point[1])

    def from_raw(self, point):
        return self.coerce(point)

    def to_raw(self, point):
        return self.coerce(point)

    def add(self, left, right):
        left = self.coerce(left)
        right = self.coerce(right)
        return left[0]+right[0], left[1]+right[1]

    def sub(self, left, right):
        left = self.coerce(left)
        right = self.coerce(right)
        return left[0]-right[0], left[1]-right[1]

    def scalar(self, scalar, point):
        point = self.coerce(point)
        return ZZ(scalar)*point[0], ZZ(scalar)*point[1]

    def is_zero(self, point):
        return self.coerce(point) == self.zero()

    def random_point(self):
        return (
            uniform_random_elliptic_point(self.curves[0]),
            uniform_random_elliptic_point(self.curves[1]))

    def descriptor(self):
        return "Product(" + ",".join(
            str(curve.j_invariant()) for curve in self.curves) + ")"


class LocalTransition:
    """One chart-completed local quotient between canonical PPAS states."""

    def __init__(self, source, target, raw_map, label):
        self.source = source
        self.target = target
        self.raw_map = raw_map
        self.label = label
        self.direct_evaluations = 0
        self.translated_evaluations = 0
        self.translation_trials = 0

    def _direct(self, point):
        point = self.source.coerce(point)
        if self.source.is_zero(point):
            return self.target.zero()
        raw_source = self.source.to_raw(point)
        raw_target = self.raw_map(raw_source)
        return self.target.from_raw(raw_target)

    def evaluate(self, point, force_translation=False, max_attempts=256):
        point = self.source.coerce(point)
        if not force_translation:
            try:
                result = self._direct(point)
                self.direct_evaluations += 1
                return result
            except RETRY_EXCEPTIONS:
                pass

        for _ in range(max_attempts):
            self.translation_trials += 1
            shift = self.source.random_point()
            try:
                shifted_image = self._direct(
                    self.source.add(point, shift))
                shift_image = self._direct(shift)
                result = self.target.sub(shifted_image, shift_image)
            except RETRY_EXCEPTIONS:
                continue
            self.translated_evaluations += 1
            return result
        raise ArithmeticError(
            f"could not leave exceptional locus for {self.label}")


def _jacobian_kernel_tuples(state, kernel_generators):
    tuples = [state.to_raw(generator) for generator in kernel_generators]
    if any(divisor[0].degree() != 2 for divisor in tuples):
        raise ValueError("Jacobian local kernel needs degree-two Mumford tuples")
    return tuples


def construct_local_transition(state, kernel_generators):
    """Dispatch one maximal-isotropic 2-torsion quotient by state type."""
    kernel_generators = tuple(
        state.coerce(generator) for generator in kernel_generators)
    if len(kernel_generators) != 2:
        raise ValueError("two local kernel generators are required")
    if any(state.is_zero(generator) for generator in kernel_generators):
        raise ValueError("local kernel generators must be nonzero")
    if any(not state.is_zero(state.scalar(2, generator))
           for generator in kernel_generators):
        raise ValueError("local kernel generators must be 2-torsion")
    if state.add(kernel_generators[0], kernel_generators[1]) in (
            kernel_generators[0], kernel_generators[1], state.zero()):
        raise ValueError("local kernel generators are dependent")

    if state.kind == "Product":
        quotient = quotient_product_22(
            state.curves[0], state.curves[1], kernel_generators)
        if quotient.kind == "product":
            target = ProductState(quotient.codomain)
            label = "Product->Product"
        else:
            target = JacobianState(quotient.h)
            label = "Product->Jacobian"
        return LocalTransition(state, target, quotient, label)

    first, second = _jacobian_kernel_tuples(
        state, kernel_generators)
    G1 = first[0].monic()
    G2 = second[0].monic()
    G3, remainder = state.h.quo_rem(G1*G2)
    if remainder != 0 or G3.degree() != 2:
        raise ValueError("Jacobian kernel does not define a quadratic splitting")
    determinant = Matrix(
        state.field, [G.padded_list(3) for G in (G1, G2, G3)]).det()
    if determinant != 0:
        next_h, quotient = FromJacToJacSafe(
            state.h, first, second)
        target = JacobianState(next_h)
        label = "Jacobian->Jacobian"
    else:
        curves, quotient = construct_split_map(
            state.h, first, second)
        target = ProductState(curves)
        label = "Jacobian->Product"
    return LocalTransition(state, target, quotient, label)


class MixedPPASChain:
    """Mutable mixed-state chain with complete point evaluation."""

    def __init__(self, initial_state):
        self.initial_state = initial_state
        self.current_state = initial_state
        self.transitions = []
        self.state_kinds = [initial_state.kind]

    def append(self, kernel_generators):
        transition = construct_local_transition(
            self.current_state, kernel_generators)
        self.transitions.append(transition)
        self.current_state = transition.target
        self.state_kinds.append(self.current_state.kind)
        return transition

    def evaluate(self, point, force_translation=False):
        current = self.initial_state.coerce(point)
        for transition in self.transitions:
            current = transition.evaluate(
                current, force_translation=force_translation)
        return current

    @classmethod
    def from_power_kernel(cls, initial_state, generators, exponent,
                          progress_callback=None):
        """Build the 2^exponent quotient by successive 2-torsion kernels."""
        chain = cls(initial_state)
        current_generators = tuple(
            initial_state.coerce(generator) for generator in generators)
        for remaining in range(exponent, 0, -1):
            state = chain.current_state
            expected_order = 2**remaining
            for generator in current_generators:
                if not state.is_zero(
                        state.scalar(expected_order, generator)):
                    raise ValueError("kernel generator has excessive order")
                if state.is_zero(
                        state.scalar(expected_order//2, generator)):
                    raise ValueError("kernel generator has insufficient order")
            local_kernel = tuple(
                state.scalar(2**(remaining-1), generator)
                for generator in current_generators)
            transition = chain.append(local_kernel)
            current_generators = tuple(
                transition.evaluate(generator)
                for generator in current_generators)
            if progress_callback is not None:
                progress_callback(
                    exponent-remaining+1, exponent, transition)
        if any(not chain.current_state.is_zero(generator)
               for generator in current_generators):
            raise ArithmeticError("power kernel did not vanish")
        chain.kernel_images = current_generators
        return chain


def _two_power_basis(E, exponent, cofactor):
    order = 2**exponent
    while True:
        P = cofactor*E.random_point()
        if not P.is_zero() and not ((order//2)*P).is_zero():
            break
    while True:
        Q = cofactor*E.random_point()
        if Q.is_zero() or ((order//2)*Q).is_zero():
            continue
        if P.weil_pairing(Q, order).multiplicative_order() == order:
            return P, Q


def _first_jacobian_graph_kernel(state):
    left = _nonzero_two_torsion(state.curves[0])
    right = _nonzero_two_torsion(state.curves[1])
    for first_image in right:
        for second_image in right:
            if first_image == second_image:
                continue
            generators = (
                (left[0], first_image),
                (left[1], second_image))
            quotient = quotient_product_22(
                state.curves[0], state.curves[1], generators)
            if quotient.kind == "jacobian":
                return tuple(state.coerce(point) for point in generators)
    raise ArithmeticError("no non-isomorphism graph kernel found")


def self_test():
    set_random_seed(20261212)
    # A four-step 2^4 chain from an elliptic product.  This exercises
    # Product->Jacobian followed by three automatically dispatched Jacobian
    # local quotients.
    p = 47
    prime_field = GF(p)
    polynomial_ring = PolynomialRing(prime_field, "T")
    T = polynomial_ring.gen()
    field = GF(p**2, name="i", modulus=T**2+1)
    E1 = EllipticCurve(field, [0, 0, 0, 1, 0])
    E2 = EllipticCurve(field, [0, 3, 0, 4, 2])
    E1.set_order((p+1)**2, num_checks=0)
    E2.set_order((p+1)**2, num_checks=0)
    P1, Q1 = _two_power_basis(E1, 4, 3)
    isomorphism = E1.isomorphism_to(E2)
    P2, Q2 = isomorphism(P1), isomorphism(Q1)
    secret = Matrix(Integers(16), [[0, 1], [1, 1]])
    alpha_P = int(secret[0, 0])*P2+int(secret[1, 0])*Q2
    alpha_Q = int(secret[0, 1])*P2+int(secret[1, 1])*Q2
    initial = ProductState((E1, E2))
    power_chain = MixedPPASChain.from_power_kernel(
        initial, ((P1, alpha_P), (Q1, alpha_Q)), 4)
    assert len(power_chain.transitions) == 4
    assert power_chain.state_kinds[0] == "Product"
    assert power_chain.state_kinds[1] == "Jacobian"

    tracked = (P1, P2)
    translated_tracked = power_chain.evaluate(
        tracked, force_translation=True)
    assert translated_tracked == power_chain.evaluate(tracked)
    assert sum(transition.translated_evaluations
               for transition in power_chain.transitions) >= 4

    # Ten deliberately mixed local steps, alternating HLP gluing and its
    # coordinate-independent splitting.  Every step is evaluated through the
    # translation path to exercise exception-chart completion.
    extension = GF(101**2, "w")
    product_left = EllipticCurve(extension, [0, -4, 0, 3, 0])
    product_right = EllipticCurve(extension, [0, -1, 0, -2, 0])
    mixed = MixedPPASChain(ProductState((product_left, product_right)))
    point = mixed.current_state.random_point()
    mixed_labels = []
    for _ in range(10):
        state = mixed.current_state
        if state.kind == "Product":
            local_kernel = _first_jacobian_graph_kernel(state)
        else:
            previous_quotient = mixed.transitions[-1].raw_map
            factors = previous_quotient.hlp_factors
            local_kernel = tuple(
                state.from_raw((factor.monic(), factor.parent().zero()))
                for factor in factors[:2])
        transition = mixed.append(local_kernel)
        point = transition.evaluate(point, force_translation=True)
        mixed_labels.append(transition.label)

    assert mixed.state_kinds == [
        "Product", "Jacobian", "Product", "Jacobian", "Product",
        "Jacobian", "Product", "Jacobian", "Product", "Jacobian",
        "Product"]
    assert mixed_labels == [
        "Product->Jacobian", "Jacobian->Product"]*5
    assert all(transition.translated_evaluations >= 1
               for transition in mixed.transitions)

    print("power-chain state kinds: " + " -> ".join(
        power_chain.state_kinds))
    print("mixed-chain labels: " + " | ".join(mixed_labels))
    print("forced translation evaluations: "
          f"{sum(t.translated_evaluations for t in mixed.transitions)}")
    print("MIXED_PPAS_CHAIN_OK")


if (__name__ == "__main__"
        and not globals().get("MIXED_CHAIN_LIBRARY_MODE", False)):
    self_test()
