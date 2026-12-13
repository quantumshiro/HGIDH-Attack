"""Degree-six to degree-five normalization for HGIDH genus-2 models.

Given a squarefree sextic h and a rational root r, use

    X = 1/(x-r),       Y = y/(x-r)^3

to obtain Y^2 = X^6 h(r+1/X), a squarefree quintic.  The implementation also
transports generic sextic Mumford divisors to the odd-degree Jacobian and back.
The inverse affine Mumford chart omits the classes meeting X=0.  Such points
are evaluated through a downstream homomorphism by random translation, rather
than pretending that every class has a degree-two affine sextic tuple.

The sextic tuples used by the Richelot code represent

    [P_1 + P_2 - (infinity_+ + infinity_-)].

The identities div(x-r)=2(r,0)-(infinity_+ + infinity_-) and
div(X)=(0,+sqrt(h_6))+(0,-sqrt(h_6))-2*infinity make the coordinate change
compatible with the two divisor conventions without an additional shift.
"""

import sys
from pathlib import Path

from sage.all import HyperellipticCurve


ROOT = Path(__file__).resolve().parent
FESTA = ROOT / "vendor" / "FESTA-SageMath"
sys.path.insert(0, str(FESTA))

UNIFORM_MUMFORD_LIBRARY_MODE = True
load(str(ROOT / "uniform_mumford_sampler.sage"))


class NormalizationChartError(ValueError):
    """The point is valid, but is outside the affine sextic Mumford chart."""


def weighted_forward_transform(poly, center, weight):
    """Return X^weight * poly(center + 1/X) as a polynomial."""
    ring = poly.parent()
    X = ring.gen()
    if poly.degree() > weight:
        raise ValueError("weight is smaller than the polynomial degree")
    result = ring.zero()
    for degree, coefficient in enumerate(poly.list()):
        result += coefficient*(center*X + 1)**degree*X**(weight-degree)
    return result


def weighted_inverse_transform(poly, center, weight):
    """Return (x-center)^weight * poly(1/(x-center))."""
    ring = poly.parent()
    x = ring.gen()
    if poly.degree() > weight:
        raise ValueError("weight is smaller than the polynomial degree")
    result = ring.zero()
    for degree, coefficient in enumerate(poly.list()):
        result += coefficient*(x-center)**(weight-degree)
    return result


class OddDegreeNormalization:
    """A verified sextic/quintic curve and Jacobian coordinate conversion."""

    def __init__(self, h, root=None):
        if h.degree() != 6 or not h.is_squarefree():
            raise ValueError("h must be a squarefree sextic")
        self.h = h
        self.ring = h.parent()
        self.field = self.ring.base_ring()
        self.x = self.ring.gen()

        rational_roots = h.roots(multiplicities=False)
        if root is None:
            if not rational_roots:
                raise ValueError("the sextic has no rational Weierstrass root")
            root = rational_roots[0]
        root = self.field(root)
        if h(root) != 0:
            raise ValueError("the selected center is not a root of h")
        self.root = root

        self.f5 = weighted_forward_transform(h, root, 6)
        if self.f5.degree() != 5 or not self.f5.is_squarefree():
            raise ArithmeticError("normalization did not produce a squarefree quintic")

        self.source_curve = HyperellipticCurve(h)
        self.target_curve = HyperellipticCurve(self.f5)
        self.source_group = self.source_curve.jacobian()(self.field)
        self.target_group = self.target_curve.jacobian()(self.field)

    def uniform_random_point(self):
        """Return an exactly uniform point of the normalized Jacobian."""
        return uniform_random_jacobian_point(self.target_group, self.f5)

    @staticmethod
    def _tuple_is_zero(divisor):
        if divisor is None:
            return True
        u, _ = divisor
        return u.degree() == 0

    def _coerce_tuple(self, divisor):
        if hasattr(divisor, "parent") and divisor.parent() == self.source_group:
            divisor = tuple(divisor)
        if divisor is None:
            return self.ring.one(), self.ring.zero()
        u, v = divisor
        u = self.ring(u)
        if u.degree() == 0:
            return self.ring.one(), self.ring.zero()
        u = u.monic()
        v = self.ring(v) % u
        return u, v

    def to_odd(self, divisor):
        """Map a generic Richelot sextic tuple to the odd-degree Jacobian."""
        u, v = self._coerce_tuple(divisor)
        if u.degree() == 0:
            return self.target_group(0)
        if u.degree() != 2:
            raise ValueError("the sextic Richelot convention requires degree-two u")
        if (v*v - self.h) % u != 0:
            raise ValueError("invalid Mumford tuple on the sextic")

        transformed_u = weighted_forward_transform(u, self.root, 2)
        if transformed_u.degree() == 0:
            return self.target_group(0)
        transformed_u = transformed_u.monic()
        transformed_v = weighted_forward_transform(v, self.root, 3)
        transformed_v %= transformed_u
        if (transformed_v*transformed_v - self.f5) % transformed_u != 0:
            raise ArithmeticError("forward point transformation failed")
        return self.target_group([transformed_u, transformed_v])

    def _from_odd_generic(self, point):
        """Inverse map when the reduced support avoids X=0."""
        point = self.target_group(point)
        u, v = tuple(point)
        u = self.ring(u)
        v = self.ring(v)
        degree = u.degree()
        if degree == 0:
            return self.ring.one(), self.ring.zero()
        if u(0) == 0:
            raise ValueError("support meets X=0")

        source_u = weighted_inverse_transform(u, self.root, degree).monic()
        source_v_function = weighted_inverse_transform(v, self.root, 3)

        if degree == 1:
            # Add the Weierstrass point (root,0) so that the effective source
            # divisor has degree two and is measured against both infinities.
            if source_u(self.root) == 0:
                raise ArithmeticError("unexpected collision with the center")
            correction = -source_v_function(self.root)/source_u(self.root)
            source_v = source_v_function + correction*source_u
            source_u *= self.x - self.root
            source_u = source_u.monic()
        elif degree == 2:
            source_v = source_v_function
        else:
            raise ValueError("target Mumford point is not reduced")

        source_v %= source_u
        if source_u.degree() != 2:
            raise ArithmeticError("inverse did not produce a sextic degree-two tuple")
        if (source_v*source_v - self.h) % source_u != 0:
            raise ArithmeticError("inverse point transformation failed")
        return source_u, source_v

    def from_odd(self, point):
        """Map a point in the inverse chart to a sextic Richelot tuple.

        The chart condition is u(0) != 0.  A point with u(0) = 0 is a valid
        Jacobian point corresponding to an old point at infinity, but it has
        no degree-two *affine* tuple in the Richelot representation used by
        this project.  Use ``evaluate_from_odd`` for a complete evaluation of
        a homomorphism at such a point.
        """
        point = self.target_group(point)
        try:
            return self._from_odd_generic(point)
        except ValueError as error:
            raise NormalizationChartError(str(error)) from error

    def evaluate_from_odd(self, point, evaluator, subtract,
                          max_attempts=256, retry_exceptions=()):
        """Completely evaluate a homomorphism given on sextic affine tuples.

        ``evaluator`` accepts a generic sextic tuple and returns a point in
        some codomain group.  ``subtract(left, right)`` performs subtraction
        in that group.  At an omitted source-chart point P, this method uses

            F(P) = F(P + S) - F(S)

        with an exactly uniform odd-Jacobian translation S.  Only chart
        failures are retried.  Formula-chart failures raised by ``evaluator``
        can also be retried by explicitly listing them in
        ``retry_exceptions``; unrelated implementation errors remain visible.
        """
        point = self.target_group(point)
        try:
            return evaluator(self.from_odd(point))
        except NormalizationChartError:
            pass
        except retry_exceptions:
            pass

        for _ in range(max_attempts):
            shift = uniform_random_jacobian_point(self.target_group, self.f5)
            try:
                shifted_tuple = self.from_odd(point + shift)
                shift_tuple = self.from_odd(shift)
                shifted_image = evaluator(shifted_tuple)
                shift_image = evaluator(shift_tuple)
            except NormalizationChartError:
                continue
            except retry_exceptions:
                continue
            return subtract(shifted_image, shift_image)
        raise ArithmeticError("could not leave the normalization chart")

    def check_roundtrip(self, point):
        point = self.target_group(point)
        return self.to_odd(self.from_odd(point)) == point


def self_test():
    global HGIDH_LIBRARY_MODE
    HGIDH_LIBRARY_MODE = True
    load(str(ROOT / "toy_hgidh_recovery_n4.sage"))

    _, _, _, _, h, D_P, D_Q = public_fixture()
    normalization = OddDegreeNormalization(h)
    assert normalization.f5.degree() == 5
    for public_point in (D_P, D_Q):
        odd_point = normalization.to_odd(public_point)
        assert 4*odd_point == normalization.target_group(0)
        assert 2*odd_point != normalization.target_group(0)

    for public_point in (D_P, D_Q):
        odd_point = normalization.to_odd(public_point)
        assert normalization.check_roundtrip(odd_point)

    generic_count = 0
    exceptional_count = 0
    for _ in range(64):
        odd_point = uniform_random_jacobian_point(
            normalization.target_group, normalization.f5)
        try:
            assert normalization.check_roundtrip(odd_point)
            generic_count += 1
        except NormalizationChartError:
            exceptional_count += 1

    # X=0 is exactly the exceptional chart corresponding to the two old
    # points at infinity; force that path through random translation.
    exceptional_y = normalization.f5(0).sqrt()
    exceptional = normalization.target_group([
        normalization.x, normalization.ring(exceptional_y)])
    assert tuple(exceptional)[0](0) == 0
    try:
        normalization.from_odd(exceptional)
        raise AssertionError("exceptional point unexpectedly entered the chart")
    except NormalizationChartError:
        pass

    # Exercise the complete translation evaluator with the homomorphism [3].
    evaluated = normalization.evaluate_from_odd(
        exceptional,
        lambda source: 3*normalization.to_odd(source),
        lambda left, right: left-right)
    assert evaluated == 3*exceptional

    for _ in range(32):
        left = uniform_random_jacobian_point(
            normalization.target_group, normalization.f5)
        right = uniform_random_jacobian_point(
            normalization.target_group, normalization.f5)
        try:
            left_source = normalization.from_odd(left)
            right_source = normalization.from_odd(right)
            sum_source = normalization.from_odd(left + right)
        except NormalizationChartError:
            continue
        assert normalization.to_odd(left_source) == left
        assert normalization.to_odd(right_source) == right
        assert normalization.to_odd(sum_source) == left + right

    print(f"sextic degree: {h.degree()}")
    print(f"quintic degree: {normalization.f5.degree()}")
    print(f"normalization root: {normalization.root}")
    print(f"random chart samples: {generic_count} generic, "
          f"{exceptional_count} exceptional")
    print("ODD_DEGREE_NORMALIZATION_OK")


if (__name__ == "__main__"
        and not globals().get("ODD_NORMALIZATION_LIBRARY_MODE", False)):
    self_test()
