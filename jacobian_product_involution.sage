"""Coordinate-independent Jacobian-to-product splitting for genus two.

For a squarefree sextic with six rational Weierstrass points, enumerate all
6! permutations, reconstruct the projective transformations preserving the
branch locus, retain non-hyperelliptic involutions, construct the two invariant
function fields, and select the pair whose push-forward kills the requested
maximal isotropic subgroup.

The quotient functions are constructed over the base field.  Formula poles
form a proper closed subset and are intentionally reported as arithmetic
exceptions; the caller's random-translation evaluator handles those points.
"""

from itertools import permutations

from sage.all import EllipticCurve, Matrix, PolynomialRing


class InvolutionSplittingError(ArithmeticError):
    pass


def _projective_key(matrix):
    entries = list(matrix.list())
    pivot = next((entry for entry in entries if entry != 0), None)
    if pivot is None:
        raise ValueError("zero projective matrix")
    return tuple(entry/pivot for entry in entries)


def _mobius_from_three(field, sources, targets):
    rows = [
        [source, 1, -target*source, -target]
        for source, target in zip(sources, targets)
    ]
    kernel = Matrix(field, rows).right_kernel()
    if kernel.dimension() != 1:
        raise ValueError("three pairs do not determine a Mobius map")
    a, b, c, d = kernel.basis()[0]
    matrix = Matrix(field, [[a, b], [c, d]])
    if matrix.det() == 0:
        raise ValueError("singular Mobius map")
    return matrix


def _mobius_value(matrix, value):
    a, b, c, d = matrix.list()
    denominator = c*value+d
    if denominator == 0:
        raise ZeroDivisionError("branch point maps to infinity")
    return (a*value+b)/denominator


def _weighted_mobius_transform(poly, matrix, weight):
    """Return (c*x+d)^weight poly((a*x+b)/(c*x+d))."""
    ring = poly.parent()
    x = ring.gen()
    a, b, c, d = matrix.list()
    numerator = a*x+b
    denominator = c*x+d
    result = ring.zero()
    for degree, coefficient in enumerate(poly.list()):
        result += (coefficient*numerator**degree
                   * denominator**(weight-degree))
    return result


def enumerate_branch_involutions(h):
    """Enumerate k-rational order-two lifts preserving the sextic branch set."""
    field = h.base_ring()
    roots = h.roots(multiplicities=False)
    if len(roots) != 6:
        raise ValueError("the sextic must have six rational distinct roots")

    involutions = []
    seen = set()
    examined = 0
    for permutation in permutations(range(6)):
        examined += 1
        if permutation == tuple(range(6)):
            continue
        if any(permutation[permutation[index]] != index for index in range(6)):
            continue
        targets = [roots[permutation[index]] for index in range(3)]
        try:
            matrix = _mobius_from_three(field, roots[:3], targets)
            if any(_mobius_value(matrix, roots[index])
                   != roots[permutation[index]] for index in range(6)):
                continue
        except (ValueError, ZeroDivisionError):
            continue

        key = _projective_key(matrix)
        if key in seen:
            continue
        seen.add(key)

        square = matrix*matrix
        if (square[0, 1] != 0 or square[1, 0] != 0
                or square[0, 0] != square[1, 1]
                or square[0, 0] == 0):
            continue
        multiplier = square[0, 0]

        transformed = _weighted_mobius_transform(h, matrix, 6)
        quotient, remainder = transformed.quo_rem(h)
        if remainder != 0 or quotient.degree() != 0:
            continue
        lift_square = field(quotient[0])

        # The lift squares to the identity precisely in the plus case.
        if lift_square != multiplier**3 or not lift_square.is_square():
            continue
        lift = lift_square.sqrt()
        involutions.append((matrix, lift))

    assert examined == 720
    return involutions, examined


class _QuadraticAlgebra:
    """K[x]/(x^2-alpha*x-beta), represented by coefficient pairs."""

    def __init__(self, field, alpha, beta):
        self.field = field
        self.alpha = field(alpha)
        self.beta = field(beta)

    def element(self, constant=0, linear=0):
        return self.field(constant), self.field(linear)

    def add(self, left, right):
        return left[0]+right[0], left[1]+right[1]

    def neg(self, value):
        return -value[0], -value[1]

    def sub(self, left, right):
        return self.add(left, self.neg(right))

    def mul(self, left, right):
        constant = left[0]*right[0] + left[1]*right[1]*self.beta
        linear = (left[0]*right[1] + left[1]*right[0]
                  + left[1]*right[1]*self.alpha)
        return constant, linear

    def power(self, value, exponent):
        result = self.element(1)
        base = value
        while exponent:
            if exponent & 1:
                result = self.mul(result, base)
            base = self.mul(base, base)
            exponent //= 2
        return result

    def inverse(self, value):
        norm = (value[0]**2 + value[0]*value[1]*self.alpha
                - value[1]**2*self.beta)
        if norm == 0:
            raise ZeroDivisionError("zero divisor in quadratic algebra")
        return ((value[0]+value[1]*self.alpha)/norm,
                -value[1]/norm)

    def divide(self, numerator, denominator):
        return self.mul(numerator, self.inverse(denominator))

    def evaluate_polynomial(self, poly, value):
        result = self.element(0)
        for coefficient in reversed(poly.list()):
            result = self.add(
                self.mul(result, value), self.element(coefficient))
        return result


def _squarefree_normalize(rational_function, polynomial_ring):
    numerator = polynomial_ring(rational_function.numerator())
    denominator = polynomial_ring(rational_function.denominator())

    numerator_factorization = numerator.factor()
    denominator_factorization = denominator.factor()
    numerator_square = polynomial_ring.one()
    numerator_odd = polynomial_ring(numerator_factorization.unit())
    denominator_square = polynomial_ring.one()
    denominator_odd = polynomial_ring(denominator_factorization.unit())

    for factor, exponent in numerator_factorization:
        numerator_square *= factor**(exponent//2)
        if exponent & 1:
            numerator_odd *= factor
    for factor, exponent in denominator_factorization:
        denominator_square *= factor**(exponent//2)
        if exponent & 1:
            denominator_odd *= factor

    squarefree = numerator_odd*denominator_odd
    multiplier = (denominator_square*denominator_odd
                  / numerator_square)
    if not squarefree.is_squarefree():
        raise InvolutionSplittingError("quotient polynomial is not squarefree")
    return squarefree, multiplier


class InvariantEllipticQuotient:
    """One elliptic quotient associated with a lifted branch involution."""

    def __init__(self, h, matrix, lift):
        self.h = h
        self.base_field = h.base_ring()
        self.source_ring = h.parent()
        self.matrix = matrix
        self.lift = self.base_field(lift)
        self.a, self.b, self.c, self.d = matrix.list()

        quotient_ring = PolynomialRing(self.base_field, "U")
        U = quotient_ring.gen()
        function_field = quotient_ring.fraction_field()
        U_function = function_field(U)

        # u=x+m(x)+lambda*x*m(x).  At most one lambda makes the quadratic
        # coefficient vanish, so these three choices suffice for p>3.
        for candidate in (0, 1, 2):
            candidate = self.base_field(candidate)
            quadratic = self.c+candidate*self.a
            if quadratic != 0:
                self.lambda_value = candidate
                break
        else:
            raise InvolutionSplittingError("no quadratic invariant generator")

        linear = (self.a+self.d+self.lambda_value*self.b
                  - self.c*U_function)
        constant = self.b-self.d*U_function
        alpha = -linear/quadratic
        beta = -constant/quadratic
        algebra = _QuadraticAlgebra(function_field, alpha, beta)
        x_element = algebra.element(0, 1)
        one = algebra.element(1)
        mobius = algebra.divide(
            algebra.element(self.b, self.a),
            algebra.element(self.d, self.c))
        invariant_u = algebra.add(
            algebra.add(x_element, mobius),
            algebra.mul(algebra.element(self.lambda_value),
                        algebra.mul(x_element, mobius)))
        if invariant_u != algebra.element(U_function):
            raise InvolutionSplittingError("invariant generator reduction failed")

        denominator = algebra.element(self.d, self.c)
        g = algebra.divide(
            algebra.element(self.lift), algebra.power(denominator, 3))
        plus_factor = algebra.add(one, g)
        if plus_factor == algebra.element(0):
            delta = algebra.sub(x_element, mobius)
            self.alternate_factor = True
            y_factor = algebra.mul(delta, algebra.sub(one, g))
        else:
            self.alternate_factor = False
            y_factor = plus_factor

        h_value = algebra.evaluate_polynomial(h, x_element)
        invariant_square = algebra.mul(
            h_value, algebra.power(y_factor, 2))
        if invariant_square[1] != 0:
            raise InvolutionSplittingError("candidate function is not invariant")

        squarefree, multiplier = _squarefree_normalize(
            invariant_square[0], quotient_ring)
        self.raw_squarefree = squarefree
        self.w_multiplier = function_field(multiplier)

        degree = squarefree.degree()
        if degree == 4:
            roots = squarefree.roots(multiplicities=False)
            if not roots:
                raise InvolutionSplittingError(
                    "quartic quotient has no rational branch point")
            self.quartic_root = roots[0]
            normalized = quotient_ring.zero()
            for index, coefficient in enumerate(squarefree.list()):
                normalized += (coefficient
                               *(self.quartic_root*U+1)**index
                               * U**(4-index))
            if normalized.degree() != 3:
                raise InvolutionSplittingError(
                    "quartic-to-cubic normalization failed")
            self.cubic = normalized
        elif degree == 3:
            self.quartic_root = None
            self.cubic = squarefree
        else:
            raise InvolutionSplittingError(
                f"unexpected elliptic quotient degree {degree}")

        coefficients = self.cubic.padded_list(4)
        c0, c1, c2, c3 = coefficients
        if c3 == 0:
            raise InvolutionSplittingError("singular cubic normalization")
        self.cubic_leading = c3
        self.curve = EllipticCurve(
            self.base_field, [0, c2, 0, c1*c3, c0*c3**2])

    def _mobius(self, x_value):
        return ((self.a*x_value+self.b)
                / (self.c*x_value+self.d))

    def _invariant_u(self, x_value):
        image = self._mobius(x_value)
        return (x_value+image
                + self.lambda_value*x_value*image)

    def point(self, x_value, y_value, field=None):
        if field is None:
            field = self.base_field
        a, b, c, d = [field(value)
                      for value in (self.a, self.b, self.c, self.d)]
        lift = field(self.lift)
        lam = field(self.lambda_value)
        x_value = field(x_value)
        y_value = field(y_value)
        denominator = c*x_value+d
        image = (a*x_value+b)/denominator
        invariant_u = x_value+image+lam*x_value*image
        g = lift/denominator**3
        if self.alternate_factor:
            y_factor = (x_value-image)*(1-g)
        else:
            y_factor = 1+g

        multiplier_numerator = self.w_multiplier.numerator()
        multiplier_denominator = self.w_multiplier.denominator()
        multiplier = (multiplier_numerator(invariant_u)
                      / multiplier_denominator(invariant_u))
        invariant_w = y_value*y_factor*multiplier
        if self.quartic_root is not None:
            if invariant_u == field(self.quartic_root):
                if invariant_w != 0:
                    raise InvolutionSplittingError(
                        "quartic normalization pole is not a branch point")
                return self.curve.change_ring(field)(0)
            local_u = 1/(invariant_u-field(self.quartic_root))
            local_w = invariant_w*local_u**2
        else:
            local_u = invariant_u
            local_w = invariant_w

        leading = field(self.cubic_leading)
        target = self.curve.change_ring(field)
        return target(leading*local_u, leading*local_w)


class JacobianProductSplitting:
    """Two quotient maps and their push-forward on affine Mumford tuples."""

    def __init__(self, h, matrix, lift):
        self.h = h
        self.base_field = h.base_ring()
        self.quotients = (
            InvariantEllipticQuotient(h, matrix, lift),
            InvariantEllipticQuotient(h, matrix, -lift),
        )
        self.curves = tuple(quotient.curve for quotient in self.quotients)

    def _map_over_field(self, divisor, field, roots):
        U, V = divisor
        V_field = V.change_ring(field)
        images = [curve.change_ring(field)(0) for curve in self.curves]
        for root in roots:
            y_value = V_field(root)
            for index, quotient in enumerate(self.quotients):
                images[index] += quotient.point(root, y_value, field)
        return tuple(images)

    def _descend_point(self, point, curve):
        if point.is_zero():
            return curve(0)
        coordinates = []
        for coordinate in (point[0], point[1]):
            lifted = coordinate.lift()
            if lifted.degree() > 0:
                raise InvolutionSplittingError(
                    "push-forward did not descend to the base field")
            coordinates.append(self.base_field(lifted[0]))
        return curve(coordinates)

    def __call__(self, divisor):
        U, V = divisor
        U = U.monic()
        V = V % U
        if U.degree() == 0:
            return self.curves[0](0), self.curves[1](0)

        roots = [root for root, multiplicity in U.roots()
                 for _ in range(multiplicity)]
        if len(roots) == U.degree():
            return self._map_over_field(
                (U, V), self.base_field, roots)
        if U.degree() != 2 or not U.is_irreducible():
            raise ValueError("unsupported non-reduced Mumford divisor")

        extension = self.base_field.extension(U, "root")
        root = extension.gen()
        roots_extension = [
            root, -extension(U[1])-root
        ]
        images = self._map_over_field(
            (U.change_ring(extension), V.change_ring(extension)),
            extension, roots_extension)
        return tuple(self._descend_point(point, curve)
                     for point, curve in zip(images, self.curves))


def construct_involution_split_map(h, kernel_P, kernel_Q):
    """Return the product and push-forward with the requested kernel."""
    involutions, examined = enumerate_branch_involutions(h)
    failures = []
    for matrix, lift in involutions:
        try:
            splitting = JacobianProductSplitting(h, matrix, lift)
            zero = (splitting.curves[0](0), splitting.curves[1](0))
            if splitting(kernel_P) != zero or splitting(kernel_Q) != zero:
                continue
            splitting.permutations_examined = examined
            splitting.involutions_tested = len(involutions)
            return splitting.curves, splitting
        except (ArithmeticError, ValueError, ZeroDivisionError) as error:
            if len(failures) < 8:
                failures.append(f"{type(error).__name__}: {error}")
    raise InvolutionSplittingError(
        f"no involution realizes the requested kernel; "
        f"{len(involutions)} involutions, failures={failures}")


def self_test():
    import sys
    from pathlib import Path

    root = Path(__file__).resolve().parent
    sys.path.insert(0, str(root / "vendor" / "FESTA-SageMath"))
    global HGIDH_LIBRARY_MODE
    HGIDH_LIBRARY_MODE = True
    load(str(root / "toy_hgidh_recovery_n4.sage"))

    _, _, _, _, h, D_P, D_Q = public_fixture()
    split_h, _, split_P, split_Q = recover_dual_chain_power_of_two(
        h, D_P, D_Q, 2)
    curves, splitting = construct_involution_split_map(
        split_h, split_P, split_Q)
    zero = (curves[0](0), curves[1](0))
    assert splitting(split_P) == zero
    assert splitting(split_Q) == zero
    assert splitting.permutations_examined == 720

    # Destroy the even normal form with a nontrivial projective coordinate
    # change.  The general involution construction must still recover the
    # same splitting kernel without recognizing an x -> -x chart.
    coordinate_change = Matrix(
        split_h.base_ring(), [[1, 1], [2, 1]])
    transformed_h = _weighted_mobius_transform(
        split_h, coordinate_change, 6)
    transformed_P = (
        _weighted_mobius_transform(
            split_P[0], coordinate_change, 2).monic(),
        transformed_h.parent().zero())
    transformed_Q = (
        _weighted_mobius_transform(
            split_Q[0], coordinate_change, 2).monic(),
        transformed_h.parent().zero())
    assert transformed_h.degree() == 6 and transformed_h.is_squarefree()
    assert any(transformed_h[index] != 0 for index in (1, 3, 5))

    transformed_curves, transformed_splitting = (
        construct_involution_split_map(
            transformed_h, transformed_P, transformed_Q))
    transformed_zero = (
        transformed_curves[0](0), transformed_curves[1](0))
    assert transformed_splitting(transformed_P) == transformed_zero
    assert transformed_splitting(transformed_Q) == transformed_zero
    assert sorted(curve.j_invariant() for curve in curves) == sorted(
        curve.j_invariant() for curve in transformed_curves)

    # Check push-forward additivity on generic Mumford divisors.
    from richelot_isogenies.divisor_arithmetic import affine_add
    samples = random_rational_divisors(transformed_h, seed=20261213)
    additivity_checks = 0
    for _ in range(64):
        left = next(samples)
        right = next(samples)
        try:
            source_sum = affine_add(transformed_h, left, right)
            left_image = transformed_splitting(left)
            right_image = transformed_splitting(right)
            sum_image = transformed_splitting(source_sum)
        except (ArithmeticError, ValueError, ZeroDivisionError):
            continue
        expected = (
            left_image[0]+right_image[0],
            left_image[1]+right_image[1])
        assert sum_image == expected
        additivity_checks += 1
        if additivity_checks == 12:
            break
    assert additivity_checks == 12

    print(f"branch permutations examined: {splitting.permutations_examined}")
    print(f"branch involutions tested: {splitting.involutions_tested}")
    print(f"quotient j-invariants: {curves[0].j_invariant()}, "
          f"{curves[1].j_invariant()}")
    print(f"non-even additivity checks: {additivity_checks}")
    print("JACOBIAN_PRODUCT_INVOLUTION_OK")


if (__name__ == "__main__"
        and not globals().get("INVOLUTION_SPLITTING_LIBRARY_MODE", False)):
    self_test()
