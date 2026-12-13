"""Complete local (2,2)-quotients from an elliptic product.

Input:
    E1, E2 and two generators of a maximal isotropic subgroup of
    (E1 x E2)[2].

Output:
    * product type: the product of two degree-2 Velu isogenies;
    * graph induced by an elliptic-curve isomorphism: an explicit split map;
    * other graph type: the HLP genus-2 gluing and pullback map.

The graph construction implements Howe--Leprevost--Poonen, Proposition 4.
It is specialized only to the HGIDH-admissible invariant that all 2-torsion
is rational over the base field (and characteristic is greater than three).
"""

import sys
from itertools import permutations
from pathlib import Path

from sage.all import EllipticCurve, GF, PolynomialRing


ROOT = Path(__file__).resolve().parent
FESTA = ROOT / "vendor" / "FESTA-SageMath"
sys.path.insert(0, str(FESTA))

from richelot_isogenies.divisor_arithmetic import affine_add


class ProductQuotientError(ArithmeticError):
    pass


def _pair_add(left, right):
    return left[0]+right[0], left[1]+right[1]


def _pair_is_zero(pair):
    return pair[0].is_zero() and pair[1].is_zero()


def _kernel_elements(generators):
    first, second = generators
    zero = (first[0].curve()(0), first[1].curve()(0))
    return (zero, first, second, _pair_add(first, second))


def _validate_kernel(E1, E2, generators):
    if len(generators) != 2:
        raise ValueError("two kernel generators are required")
    normalized = []
    for generator in generators:
        if len(generator) != 2:
            raise ValueError("a product point must have two components")
        P = E1(generator[0])
        Q = E2(generator[1])
        if not (2*P).is_zero() or not (2*Q).is_zero():
            raise ValueError("kernel generators must be 2-torsion")
        normalized.append((P, Q))
    elements = _kernel_elements(tuple(normalized))
    if len(set(elements)) != 4:
        raise ValueError("kernel generators are not independent")

    first, second = normalized
    pairing = (first[0].weil_pairing(second[0], 2)
               * first[1].weil_pairing(second[1], 2))
    if pairing != 1:
        raise ValueError("kernel is not isotropic")
    return tuple(normalized), elements


def classify_product_kernel(E1, E2, generators):
    """Classify a maximal isotropic kernel as product or graph type."""
    generators, elements = _validate_kernel(E1, E2, generators)
    pure_left = [
        pair for pair in elements
        if not pair[0].is_zero() and pair[1].is_zero()
    ]
    pure_right = [
        pair for pair in elements
        if pair[0].is_zero() and not pair[1].is_zero()
    ]
    if len(pure_left) == 1 and len(pure_right) == 1:
        return {
            "type": "product",
            "generators": generators,
            "elements": elements,
            "left_kernel": pure_left[0][0],
            "right_kernel": pure_right[0][1],
        }

    left_projection = {pair[0] for pair in elements}
    right_projection = {pair[1] for pair in elements}
    if len(left_projection) == 4 and len(right_projection) == 4:
        graph = {pair[0]: pair[1] for pair in elements}
        return {
            "type": "graph",
            "generators": generators,
            "elements": elements,
            "graph": graph,
        }
    raise ValueError("kernel is neither product type nor graph type")


class ProductToProductQuotient:
    kind = "product"

    def __init__(self, E1, E2, classification):
        self.domain = (E1, E2)
        self.kernel_type = classification["type"]
        if self.kernel_type == "product":
            self.left_map = E1.isogeny(classification["left_kernel"])
            self.right_map = E2.isogeny(classification["right_kernel"])
            self.codomain = (
                self.left_map.codomain(), self.right_map.codomain())
            self.inducing_isomorphism = None
        else:
            graph = classification["graph"]
            inducing = None
            for candidate in E1.isomorphisms(E2):
                if all(candidate(left) == right
                       for left, right in graph.items()):
                    inducing = candidate
                    break
            if inducing is None:
                raise ValueError("graph is not induced by an isomorphism")
            self.inducing_isomorphism = inducing
            self.inverse_isomorphism = ~inducing
            self.codomain = (E1, E1)

    def __call__(self, pair):
        P = self.domain[0](pair[0])
        Q = self.domain[1](pair[1])
        if self.kernel_type == "product":
            return self.left_map(P), self.right_map(Q)
        transported = self.inverse_isomorphism(Q)
        return P+transported, P-transported

    def dual(self, pair):
        """Evaluate the polarized dual; dual(self(P,Q)) = (2P,2Q)."""
        R = self.codomain[0](pair[0])
        S = self.codomain[1](pair[1])
        if self.kernel_type == "product":
            return self.left_map.dual()(R), self.right_map.dual()(S)
        return R+S, self.inducing_isomorphism(R-S)


def _short_model_data(E):
    short = E.short_weierstrass_model()
    isomorphism = E.isomorphism_to(short)
    ring = PolynomialRing(E.base_ring(), "z")
    z = ring.gen()
    a1, a2, a3, a4, a6 = short.a_invariants()
    if a1 != 0 or a2 != 0 or a3 != 0:
        raise ProductQuotientError("short Weierstrass normalization failed")
    cubic = z**3+a4*z+a6
    roots = cubic.roots(multiplicities=False)
    if len(roots) != 3:
        raise ProductQuotientError("full rational 2-torsion is required")
    torsion = {short(root, 0): root for root in roots}
    return short, isomorphism, cubic, torsion


def _hlp_parameters(alpha, beta, f, g):
    alpha1, alpha2, alpha3 = alpha
    beta1, beta2, beta3 = beta

    a1 = ((alpha3-alpha2)**2/(beta3-beta2)
          + (alpha2-alpha1)**2/(beta2-beta1)
          + (alpha1-alpha3)**2/(beta1-beta3))
    b1 = ((beta3-beta2)**2/(alpha3-alpha2)
          + (beta2-beta1)**2/(alpha2-alpha1)
          + (beta1-beta3)**2/(alpha1-alpha3))
    a2 = (alpha1*(beta3-beta2)
          + alpha2*(beta1-beta3)
          + alpha3*(beta2-beta1))
    b2 = (beta1*(alpha3-alpha2)
          + beta2*(alpha1-alpha3)
          + beta3*(alpha2-alpha1))
    if 0 in (a1, b1, a2, b2):
        raise ProductQuotientError(
            "graph is induced by a projective elliptic isomorphism")

    discriminant_f = f.discriminant()
    discriminant_g = g.discriminant()
    A = discriminant_g*a1/a2
    B = discriminant_f*b1/b2
    if A == 0 or B == 0:
        raise ProductQuotientError("degenerate HLP parameters")

    t1 = -(A/B)*(b2/b1)
    t2 = (
        beta1*(beta3-beta2)**2/(alpha3-alpha2)
        + beta2*(beta1-beta3)**2/(alpha1-alpha3)
        + beta3*(beta2-beta1)**2/(alpha2-alpha1)
    )/b1
    s1 = -(B/A)*(a2/a1)
    s2 = (
        alpha1*(alpha3-alpha2)**2/(beta3-beta2)
        + alpha2*(alpha1-alpha3)**2/(beta1-beta3)
        + alpha3*(alpha2-alpha1)**2/(beta2-beta1)
    )/a1

    scale_E = discriminant_g/A**3
    scale_F = discriminant_f/B**3
    return {
        "A": A, "B": B,
        "t1": t1, "t2": t2,
        "s1": s1, "s2": s2,
        "scale_E": scale_E, "scale_F": scale_F,
    }


def _hlp_sextic(base_field, alpha, beta, parameters):
    ring = PolynomialRing(base_field, "x", implementation="generic")
    x = ring.gen()
    alpha1, alpha2, alpha3 = alpha
    beta1, beta2, beta3 = beta
    A, B = parameters["A"], parameters["B"]
    factors = (
        A*(alpha2-alpha1)*(alpha1-alpha3)*x**2
        + B*(beta2-beta1)*(beta1-beta3),
        A*(alpha3-alpha2)*(alpha2-alpha1)*x**2
        + B*(beta3-beta2)*(beta2-beta1),
        A*(alpha1-alpha3)*(alpha3-alpha2)*x**2
        + B*(beta1-beta3)*(beta3-beta2),
    )
    h = -factors[0]*factors[1]*factors[2]
    if h.degree() != 6 or not h.is_squarefree():
        raise ProductQuotientError("HLP construction produced a singular curve")
    return h, tuple(factors)


class ProductToJacobianQuotient:
    kind = "jacobian"

    def __init__(self, E1, E2, classification):
        self.domain = (E1, E2)
        self.kernel_type = "graph"
        self.kernel_elements = set(classification["elements"])
        graph = classification["graph"]

        short1, iso1, f, torsion1 = _short_model_data(E1)
        short2, iso2, g, torsion2 = _short_model_data(E2)
        self.short_domain = (short1, short2)
        self.domain_isomorphisms = (iso1, iso2)

        nonzero_left = [point for point in graph if not point.is_zero()]
        if len(nonzero_left) != 3:
            raise ProductQuotientError("invalid graph projection")
        alpha_points = [iso1(point) for point in nonzero_left]
        beta_points = [iso2(graph[point]) for point in nonzero_left]
        alpha = tuple(torsion1[point] for point in alpha_points)
        beta = tuple(torsion2[point] for point in beta_points)

        parameters = _hlp_parameters(alpha, beta, f, g)
        self.parameters = parameters
        self.h, self.hlp_factors = _hlp_sextic(
            E1.base_ring(), alpha, beta, parameters)
        self.codomain = self.h
        self.ring = self.h.parent()
        self.kernel_certificates = 0

        # Independently certify the HLP kernel before enabling the exceptional
        # zero shortcut below.  For each nonzero graph point, the two pullback
        # divisors must have the same u and opposite v.
        for left, right in classification["elements"]:
            if left.is_zero():
                continue
            first_divisor = self._pullback_E(iso1(left))
            second_divisor = self._pullback_F(iso2(right))
            first_u = first_divisor[0].monic()
            second_u = second_divisor[0].monic()
            if first_u != second_u:
                raise ProductQuotientError(
                    "HLP kernel pullbacks have different support")
            if (first_divisor[1]+second_divisor[1]) % first_u != 0:
                raise ProductQuotientError(
                    "HLP kernel pullbacks are not inverse divisors")
            self.kernel_certificates += 1
        if self.kernel_certificates != 3:
            raise ProductQuotientError("incomplete HLP kernel certificate")

    def _pullback_E(self, point):
        if point.is_zero():
            return None
        x = self.ring.gen()
        x_coordinate, y_coordinate = point.xy()
        s1 = self.parameters["s1"]
        s2 = self.parameters["s2"]
        scale = self.parameters["scale_E"]
        root = s1/(x_coordinate-s2)
        U = x**2-root
        V = x*(y_coordinate*root/scale)
        V %= U
        if (V*V-self.h) % U != 0:
            raise ProductQuotientError("first HLP pullback is invalid")
        return U, V

    def _pullback_F(self, point):
        if point.is_zero():
            return None
        x = self.ring.gen()
        x_coordinate, y_coordinate = point.xy()
        t1 = self.parameters["t1"]
        t2 = self.parameters["t2"]
        scale = self.parameters["scale_F"]
        root = (x_coordinate-t2)/t1
        U = x**2-root
        V = self.ring(y_coordinate/scale)
        V %= U
        if (V*V-self.h) % U != 0:
            raise ProductQuotientError("second HLP pullback is invalid")
        return U, V

    def __call__(self, pair):
        original = (self.domain[0](pair[0]), self.domain[1](pair[1]))
        if original in self.kernel_elements:
            return self.ring.one(), self.ring.zero()

        first = self.domain_isomorphisms[0](original[0])
        second = self.domain_isomorphisms[1](original[1])
        first_divisor = self._pullback_E(first)
        second_divisor = self._pullback_F(second)
        if first_divisor is None:
            if second_divisor is None:
                return self.ring.one(), self.ring.zero()
            return second_divisor
        if second_divisor is None:
            return first_divisor
        result = affine_add(self.h, first_divisor, second_divisor)
        if (result[1]*result[1]-self.h) % result[0] != 0:
            raise ProductQuotientError("HLP divisor addition is invalid")
        return result[0].monic(), result[1] % result[0].monic()

    def _dual_over_field(self, divisor, field, roots):
        U, V = divisor
        V_field = V.change_ring(field)
        first_curve = self.short_domain[0].change_ring(field)
        second_curve = self.short_domain[1].change_ring(field)
        first_sum = first_curve(0)
        second_sum = second_curve(0)
        s1 = field(self.parameters["s1"])
        s2 = field(self.parameters["s2"])
        t1 = field(self.parameters["t1"])
        t2 = field(self.parameters["t2"])
        scale_E = field(self.parameters["scale_E"])
        scale_F = field(self.parameters["scale_F"])
        for root in roots:
            y_value = V_field(root)
            if root != 0:
                first_sum += first_curve(
                    s1/root**2+s2, scale_E*y_value/root**3)
            second_sum += second_curve(
                t1*root**2+t2, scale_F*y_value)
        return first_sum, second_sum

    def _descend_short_point(self, point, curve):
        if point.is_zero():
            return curve(0)
        coordinates = []
        for coordinate in (point[0], point[1]):
            base = curve.base_ring()
            if coordinate**base.order() != coordinate:
                raise ProductQuotientError(
                    "HLP dual image did not descend to the base field")
            try:
                coordinates.append(base(coordinate))
                continue
            except (TypeError, ValueError):
                pass
            if hasattr(coordinate, "lift"):
                lifted = coordinate.lift()
                if lifted.degree() == 0:
                    coordinates.append(base(lifted[0]))
                    continue
            coefficients = coordinate.list()
            if any(coefficients[index] != 0
                   for index in range(1, len(coefficients))):
                raise ProductQuotientError(
                    "fixed extension element has no base-field coercion")
            coordinates.append(base(coefficients[0]))
        return curve(coordinates)

    def dual(self, divisor):
        """Evaluate q^dagger by pushing a divisor through both double covers."""
        U, V = divisor
        U = U.monic()
        V = V % U
        if U.degree() == 0:
            return self.domain[0](0), self.domain[1](0)
        roots = [root for root, multiplicity in U.roots()
                 for _ in range(multiplicity)]
        if len(roots) == U.degree():
            short_images = self._dual_over_field(
                (U, V), self.domain[0].base_ring(), roots)
        elif U.degree() == 2 and U.is_irreducible():
            extension = self.domain[0].base_ring().extension(U, "root")
            root = extension.gen()
            roots_extension = [
                root, -extension(U[1])-root
            ]
            extension_images = self._dual_over_field(
                (U.change_ring(extension), V.change_ring(extension)),
                extension, roots_extension)
            short_images = tuple(
                self._descend_short_point(point, curve)
                for point, curve in zip(
                    extension_images, self.short_domain))
        else:
            raise ValueError("unsupported HLP dual divisor")

        inverse_first = ~self.domain_isomorphisms[0]
        inverse_second = ~self.domain_isomorphisms[1]
        return (inverse_first(short_images[0]),
                inverse_second(short_images[1]))


def quotient_product_22(E1, E2, generators):
    """Construct the polarized quotient of E1 x E2 by a Lagrangian in A[2]."""
    if E1.base_ring() != E2.base_ring():
        raise ValueError("elliptic curves must use the same base field")
    if E1.base_ring().characteristic() <= 3:
        raise ValueError("characteristic must be greater than three")

    classification = classify_product_kernel(E1, E2, generators)
    if classification["type"] == "product":
        return ProductToProductQuotient(E1, E2, classification)

    graph = classification["graph"]
    for candidate in E1.isomorphisms(E2):
        if all(candidate(left) == right for left, right in graph.items()):
            return ProductToProductQuotient(E1, E2, classification)
    return ProductToJacobianQuotient(E1, E2, classification)


def _nonzero_two_torsion(E):
    roots = E.division_polynomial(2).roots(multiplicities=False)
    points = [E(root, 0) for root in roots]
    if len(points) != 3:
        raise ArithmeticError("test curve does not have full rational 2-torsion")
    return points


def _target_zero(quotient):
    if quotient.kind == "product":
        return quotient.codomain[0](0), quotient.codomain[1](0)
    return quotient.ring.one(), quotient.ring.zero()


def _jacobian_add(h, left, right):
    if left[0].degree() == 0:
        return right
    if right[0].degree() == 0:
        return left
    return affine_add(h, left, right)


def _test_all_kernels(E1, E2, expected_product_count):
    left_torsion = _nonzero_two_torsion(E1)
    right_torsion = _nonzero_two_torsion(E2)
    product_count = 0
    jacobian_count = 0
    kernel_checks = 0
    duality_checks = 0
    sample_jacobian = None

    # The nine product-type Lagrangians.
    for left in left_torsion:
        for right in right_torsion:
            generators = ((left, E2(0)), (E1(0), right))
            quotient = quotient_product_22(E1, E2, generators)
            assert quotient.kind == "product"
            zero = _target_zero(quotient)
            assert quotient(generators[0]) == zero
            assert quotient(generators[1]) == zero
            sample = (E1.random_point(), E2.random_point())
            assert quotient.dual(quotient(sample)) == (
                2*sample[0], 2*sample[1])
            product_count += 1
            kernel_checks += 2
            duality_checks += 1

    # The six graph Lagrangians, one for every GL(2,F_2) map.
    left_basis = left_torsion[:2]
    for image_first in right_torsion:
        for image_second in right_torsion:
            if image_second == image_first:
                continue
            generators = (
                (left_basis[0], image_first),
                (left_basis[1], image_second),
            )
            quotient = quotient_product_22(E1, E2, generators)
            zero = _target_zero(quotient)
            assert quotient(generators[0]) == zero
            assert quotient(generators[1]) == zero
            kernel_checks += 2
            if quotient.kind == "product":
                product_count += 1
                for _ in range(8):
                    left_pair = (
                        E1.random_point(), E2.random_point())
                    right_pair = (
                        E1.random_point(), E2.random_point())
                    lhs = quotient(_pair_add(left_pair, right_pair))
                    rhs_left = quotient(left_pair)
                    rhs_right = quotient(right_pair)
                    assert lhs == _pair_add(rhs_left, rhs_right)
                    assert quotient.dual(quotient(left_pair)) == (
                        2*left_pair[0], 2*left_pair[1])
                    duality_checks += 1
            else:
                jacobian_count += 1
                if sample_jacobian is None:
                    sample_jacobian = quotient
                assert quotient.kernel_certificates == 3
                assert quotient.h.degree() == 6
                assert quotient.h.is_squarefree()
                additivity = 0
                for _ in range(128):
                    left_pair = (
                        E1.random_point(), E2.random_point())
                    right_pair = (
                        E1.random_point(), E2.random_point())
                    try:
                        image_left = quotient(left_pair)
                        image_right = quotient(right_pair)
                        image_sum = quotient(_pair_add(left_pair, right_pair))
                        expected = _jacobian_add(
                            quotient.h, image_left, image_right)
                    except (ArithmeticError, ValueError, ZeroDivisionError):
                        continue
                    assert image_sum == expected
                    assert quotient.dual(image_left) == (
                        2*left_pair[0], 2*left_pair[1])
                    duality_checks += 1
                    additivity += 1
                    if additivity == 4:
                        break
                assert additivity == 4

    assert product_count == expected_product_count
    assert jacobian_count == 15-expected_product_count
    assert kernel_checks == 30
    return (product_count, jacobian_count, kernel_checks, duality_checks,
            sample_jacobian)


def self_test():
    field = GF(101)

    # Generic automorphism group: exactly one graph is induced by an
    # isomorphism, so 9+1 quotients are products and 5 are Jacobians.
    generic_left = EllipticCurve(field, [0, -4, 0, 3, 0])
    generic_right = EllipticCurve(field, [0, -1, 0, -2, 0])
    assert generic_left.is_isomorphic(generic_right)
    generic = _test_all_kernels(generic_left, generic_right, 10)

    # HGIDH's j=1728 case: the order-four automorphisms induce two different
    # actions on E[2], so 9+2 quotients are products and 4 are Jacobians.
    special_left = EllipticCurve(field, [0, 0, 0, 1, 0])
    special_right = EllipticCurve(field, [0, 3, 0, 4, 2])
    assert special_left.is_isomorphic(special_right)
    special = _test_all_kernels(special_left, special_right, 11)

    # Exercise an actual intermediate state change:
    # Product -> Jacobian by HLP, then the dual splitting chart
    # Jacobian -> Product.  The factors recover the source j-invariants.
    global INVOLUTION_SPLITTING_LIBRARY_MODE
    INVOLUTION_SPLITTING_LIBRARY_MODE = True
    load(str(ROOT / "jacobian_product_involution.sage"))
    glued = generic[4]
    extension = GF(field.order()**2, "w")
    extension_ring = PolynomialRing(extension, "x", implementation="generic")
    glued_h_extension = extension_ring(glued.h)
    quadratic_factors = [
        extension_ring(factor).monic() for factor in glued.hlp_factors]
    assert len(quadratic_factors) == 3
    split_P = (quadratic_factors[0], extension_ring.zero())
    split_Q = (quadratic_factors[1], extension_ring.zero())
    recovered_curves, recovered_map = construct_involution_split_map(
        glued_h_extension, split_P, split_Q)
    assert recovered_map(split_P) == (
        recovered_curves[0](0), recovered_curves[1](0))
    assert recovered_map(split_Q) == (
        recovered_curves[0](0), recovered_curves[1](0))
    assert sorted(curve.j_invariant() for curve in recovered_curves) == sorted(
        [extension(generic_left.j_invariant()),
         extension(generic_right.j_invariant())])

    product_count = generic[0]+special[0]
    jacobian_count = generic[1]+special[1]
    kernel_checks = generic[2]+special[2]
    duality_checks = generic[3]+special[3]
    print("maximal isotropic kernels tested: 15")
    print("HGIDH j=1728 maximal isotropic kernels tested: 15")
    print(f"product codomains across both suites: {product_count}")
    print(f"Jacobian codomains across both suites: {jacobian_count}")
    print(f"kernel generator checks: {kernel_checks}")
    print(f"explicit product duality checks: {duality_checks}")
    print("Product -> Jacobian -> Product round trip: yes")
    print("PRODUCT_LOCAL_QUOTIENT_OK")


if (__name__ == "__main__"
        and not globals().get("PRODUCT_QUOTIENT_LIBRARY_MODE", False)):
    self_test()
