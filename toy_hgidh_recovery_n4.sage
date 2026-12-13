"""N=4 HGIDH dual-isogeny recovery experiment.

The generator and attacker are separated at the function boundary.  The attack
receives only public curves, bases, h, D_P and D_Q.
"""

import sys
import argparse
import contextlib
import io
from itertools import permutations
from pathlib import Path

from sage.all import (
    GF, PolynomialRing, EllipticCurve, HyperellipticCurve, Matrix, Integers,
    vector, set_random_seed)


ROOT = Path(__file__).resolve().parent
FESTA = ROOT / "vendor" / "FESTA-SageMath"
sys.path.insert(0, str(FESTA))

from richelot_isogenies.divisor_arithmetic import affine_dbl_iter
from richelot_isogenies.richelot_isogenies import (
    FromProdToJac, FromJacToJac, FromJacToProd, _check_maximally_isotropic)

INVOLUTION_SPLITTING_LIBRARY_MODE = True
load(str(ROOT / "jacobian_product_involution.sage"))


def torsion_basis_4(E):
    points = E.points()
    P = next(T for T in points if T.order() == 4)
    Q = next(T for T in points
             if T.order() == 4 and P.weil_pairing(T, 4).multiplicative_order() == 4)
    return P, Q


def setup():
    p = 23
    Fp = GF(p)
    T = PolynomialRing(Fp, "T")
    t = T.gen()
    F = GF(p**2, name="i", modulus=t**2 + 1)
    i = F.gen()
    E1 = EllipticCurve(F, [0, 0, 0, 1, 0])
    A2 = (F(9)/2).sqrt()
    E2 = EllipticCurve(F, [0, A2, 0, 1, 0])
    P1, Q1 = torsion_basis_4(E1)
    R2, S2 = torsion_basis_4(E2)
    if P1.weil_pairing(Q1, 4) != R2.weil_pairing(S2, 4):
        S2 = -S2
    # A determinant-one lift of the desired mod-2 basis change.
    P2, Q2 = R2 + S2, R2 + 2*S2
    assert P1.weil_pairing(Q1, 4) == P2.weil_pairing(Q2, 4)
    return p, (E1, E2), (P1, Q1), (P2, Q2)


def public_fixture():
    p, curves, basis1, basis2 = setup()
    F = curves[0].base_ring()
    i = F.gen()
    R = PolynomialRing(F, "x", implementation="generic")
    x = R.gen()
    h = ((7*i + 6)*x**6 + (21*i + 8)*x**5 + (16*i + 6)*x**4
         + (15*i + 15)*x**3 + (15*i + 17)*x**2
         + (4*i + 22)*x + 19*i + 3)
    D_P = (22*i*x**2 + (5*i + 18)*x + 14*i + 14,
           (22*i + 10)*x + 15*i + 20)
    D_Q = ((i + 10)*x**2 + (2*i + 15)*x + 13*i + 17,
           (22*i + 17)*x + 13*i + 6)
    return p, curves, basis1, basis2, h, D_P, D_Q


def matrix_action(M, P, Q, column):
    return int(M[0, column])*P + int(M[1, column])*Q


def jacobian_double(h, D):
    C = HyperellipticCurve(h)
    group = C.jacobian()(h.base_ring())
    u = D[0].monic()
    v = D[1] % u
    doubled = 2*group([u, v])
    return doubled[0], doubled[1]


def is_zero_divisor(h, D):
    if D is None:
        return True
    C = HyperellipticCurve(h)
    group = C.jacobian()(h.base_ring())
    u = D[0].monic()
    v = D[1] % u
    return group([u, v]) == group([h.parent()(1), h.parent()(0)])


def evaluate_glue_safe(h, glue, pair):
    """Evaluate a gluing map, using Sage group addition on exceptional pairs."""
    left, right = pair
    if not left or not right:
        return glue(pair)
    D1 = glue((left, left.curve()(0)))
    D2 = glue((right.curve()(0), right))
    group = HyperellipticCurve(h).jacobian()(h.base_ring())
    A = group([D1[0].monic(), D1[1] % D1[0].monic()])
    B = group([D2[0].monic(), D2[1] % D2[0].monic()])
    image = A + B
    if image[0] == 1:
        return None
    return image[0], image[1]


def gluing_kernel_matrix(h, glue, basis1, basis2):
    """Measure the actual graph killed by a compact gluing formula."""
    F2 = GF(2)
    mapping = {}
    killed = []
    for a in range(2):
        for b in range(2):
            left = a*basis1[0] + b*basis1[1]
            matches = []
            for c in range(2):
                for d in range(2):
                    right = c*basis2[0] + d*basis2[1]
                    if is_zero_divisor(h, evaluate_glue_safe(h, glue, (left, right))):
                        matches.append((c, d))
                        killed.append(((a, b), (c, d)))
            if len(matches) != 1:
                raise AssertionError(f"gluing kernel is not a graph: {matches}")
            mapping[(a, b)] = matches[0]
    if len(killed) != 4:
        raise AssertionError(f"unexpected gluing-kernel size: {len(killed)}")
    col1 = mapping[(1, 0)]
    col2 = mapping[(0, 1)]
    M2 = Matrix(F2, [[col1[0], col2[0]], [col1[1], col2[1]]])
    return M2


def lift_secret_matrix(M2):
    Z4 = Integers(4)
    identity = Matrix.identity(Z4, 2)
    for mask in range(16):
        entries = [int(M2.list()[j]) + 2*((mask >> j) & 1) for j in range(4)]
        M = Matrix(Z4, 2, 2, entries)
        if M.det() == -1 and (identity - M).det().is_unit():
            return M
    raise AssertionError(f"no admissible lift of {M2}")


def safe_richelot_map(corr, D):
    """Reference Richelot evaluation using xgcd instead of a fast inverse."""
    U, V = D
    U = U.monic()
    V = V % U
    s, prod = -U[1], U[0]
    g1red = corr.G1 - U
    g2red = corr.G2 - U
    g11, g10 = g1red[1], g1red[0]
    g21, g20 = g2red[1], g2red[0]

    Px = ((g11*g11*prod + g11*g10*s + g10*g10) * corr.H11
          + (2*g11*g21*prod + (g11*g20 + g21*g10)*s + 2*g10*g20) * corr.H12
          + (g21*g21*prod + g21*g20*s + g20*g20) * corr.H22)
    v1, v0 = V[1], V[0]
    Py2 = v1*v1*prod + v1*v0*s + v0*v0
    Py1 = ((2*v1*g11*prod + v1*g10*s + v0*g11*s + 2*v0*g10)*corr.x
           - (v1*g11*s*prod + 2*v1*g10*prod
              + v0*g11*(s*s - 2*prod) + v0*g10*s))
    Py1 *= corr.H1
    Py0 = corr.H11 * U * (g11*g11*prod + g11*g10*s + g10*g10)
    gcd, Py1inv, _ = Py1.xgcd(Px)
    if gcd.degree() != 0:
        raise ZeroDivisionError("exceptional Richelot evaluation")
    Py1inv /= gcd[0]
    Py = (-Py1inv * (Py2*corr.hnew + Py0)) % Px
    Dx, rem = (corr.hnew - Py*Py).quo_rem(Px)
    if rem != 0:
        raise ArithmeticError("Richelot correspondence did not divide exactly")
    Dy = (-Py) % Dx
    if (corr.hnew - Dy*Dy) % Dx != 0:
        raise ArithmeticError("invalid Richelot image")
    return Dx, Dy


def FromJacToJacSafe(h, D1, D2):
    hnew, fast_map = FromJacToJac(h, D1, D2)
    corr = fast_map.__self__

    def direct_map(D):
        errors = []
        for mapper in (fast_map, lambda point: safe_richelot_map(corr, point)):
            try:
                image = mapper(D)
                if (hnew - image[1]**2) % image[0] == 0:
                    return image
                errors.append("invalid image")
            except (ArithmeticError, ZeroDivisionError, ValueError) as error:
                errors.append(str(error))
        raise ArithmeticError("; ".join(errors))

    def as_group_point(group, D):
        u = D[0].monic()
        return group([u, D[1] % u])

    def translation_candidates():
        R = h.parent()
        x = R.gen()
        for produced in range(256):
            points = []
            while len(points) < 2:
                x0 = h.base_ring().random_element()
                if points and x0 == points[0][0]:
                    continue
                value = h(x0)
                if not value.is_square():
                    continue
                y0 = value.sqrt()
                if (produced + len(points)) & 1:
                    y0 = -y0
                points.append((x0, y0))
            (x1, y1), (x2, y2) = points
            U = (x - x1)*(x - x2)
            slope = (y2 - y1)/(x2 - x1)
            V = slope*(x - x1) + y1
            yield U.monic(), V % U

    source_group = HyperellipticCurve(h).jacobian()(h.base_ring())
    target_group = HyperellipticCurve(hnew).jacobian()(hnew.base_ring())

    def evaluate(D):
        try:
            return direct_map(D)
        except (ArithmeticError, ZeroDivisionError, ValueError):
            source_D = as_group_point(source_group, D)
            failures = []
            for shift in translation_candidates():
                shifted = source_D + as_group_point(source_group, shift)
                if shifted[0] == 1:
                    continue
                shifted_D = (shifted[0], shifted[1])
                try:
                    image_shift = direct_map(shift)
                    image_sum = direct_map(shifted_D)
                except (ArithmeticError, ZeroDivisionError, ValueError) as error:
                    if len(failures) < 5:
                        failures.append(str(error))
                    continue
                result = (as_group_point(target_group, image_sum)
                          - as_group_point(target_group, image_shift))
                if result[0] == 1:
                    return hnew.parent()(1), hnew.parent()(0)
                return result[0], result[1]
        raise ArithmeticError(
            f"unable to leave the exceptional Richelot locus: {failures}")

    return hnew, evaluate


def generate_public_instance(curves, basis1, basis2):
    E1, E2 = curves
    P1, Q1 = basis1
    P2, Q2 = basis2
    # Build a compact gluing and determine the graph it actually kills after
    # its internal root normalization.
    h0, glue = FromProdToJac(2*P1, 2*Q1, 2*Q2, 2*(P2 + Q2))
    M2 = gluing_kernel_matrix(h0, glue, (2*P1, 2*Q1), (2*P2, 2*Q2))
    if (Matrix.identity(GF(2), 2) - M2).det() == 0:
        raise AssertionError(f"public diagonal would not be independent: {M2}")
    secret = lift_secret_matrix(M2)
    alpha_P = matrix_action(secret, P2, Q2, 0)
    alpha_Q = matrix_action(secret, P2, Q2, 1)

    check, _ = _check_maximally_isotropic(P1, Q1, alpha_P, alpha_Q, 2)
    assert check
    assert is_zero_divisor(h0, evaluate_glue_safe(h0, glue, (2*P1, 2*alpha_P)))
    assert is_zero_divisor(h0, evaluate_glue_safe(h0, glue, (2*Q1, 2*alpha_Q)))
    K1_mid = evaluate_glue_safe(h0, glue, (P1, alpha_P))
    K2_mid = evaluate_glue_safe(h0, glue, (Q1, alpha_Q))
    doubled_mid = (jacobian_double(h0, K1_mid), jacobian_double(h0, K2_mid))
    if any(D[0] != 1 for D in doubled_mid):
        raise AssertionError(f"gluing evaluation is not a homomorphism on kernel lifts: {doubled_mid}")
    if h0 % K1_mid[0] != 0 or h0 % K2_mid[0] != 0:
        raise AssertionError(
            f"middle kernel polynomials do not divide h: {K1_mid}, {K2_mid}; "
            f"remainders={h0 % K1_mid[0]}, {h0 % K2_mid[0]}")
    h, rho = FromJacToJacSafe(h0, K1_mid, K2_mid)
    assert h.is_squarefree(), "secret codomain is singular"

    pre_D_P = evaluate_glue_safe(h0, glue, (P1, P2))
    pre_D_Q = evaluate_glue_safe(h0, glue, (Q1, Q2))
    for label, D in (("pre_D_P", pre_D_P), ("pre_D_Q", pre_D_Q)):
        if (h0 - D[1]**2) % D[0] != 0:
            raise AssertionError(f"{label} is not on the intermediate Jacobian: {D}")
    D_P = rho(pre_D_P)
    D_Q = rho(pre_D_Q)
    for label, D in (("D_P", D_P), ("D_Q", D_Q)):
        if (h - D[1]**2) % D[0] != 0:
            raise AssertionError(
                f"{label} is not on the public Jacobian: {D}; "
                f"hmod={h % D[0]}; v2mod={(D[1]**2) % D[0]}")
    two_D_P = jacobian_double(h, D_P)
    two_D_Q = jacobian_double(h, D_Q)
    if two_D_P[1] != 0 or two_D_Q[1] != 0:
        raise AssertionError(f"public images are not order four: {two_D_P}, {two_D_Q}")
    assert two_D_P[0] != two_D_Q[0]
    return secret, h, D_P, D_Q


def repeated_double(h, D, count):
    if count == 0:
        return D
    group = HyperellipticCurve(h).jacobian()(h.base_ring())
    u = D[0].monic()
    point = group([u, D[1] % u])
    with contextlib.redirect_stdout(io.StringIO()):
        result = (2**count)*point
    return result[0], result[1]


def recover_dual_chain_power_of_two(h, D_P, D_Q, exponent):
    """Construct the Jacobian stages of a public-kernel dual 2-power chain."""
    maps = []
    current_P, current_Q = D_P, D_Q
    current_h = h
    for remaining in range(exponent, 1, -1):
        kernel_P = repeated_double(current_h, current_P, remaining - 1)
        kernel_Q = repeated_double(current_h, current_Q, remaining - 1)
        next_h, step = FromJacToJacSafe(current_h, kernel_P, kernel_Q)
        current_P = step(current_P)
        current_Q = step(current_Q)
        current_h = next_h
        maps.append(step)

    split_P, split_Q = current_P, current_Q
    assert split_P[1] == 0 and split_Q[1] == 0
    G1 = split_P[0].monic()
    G2 = split_Q[0].monic()
    G3, rem = current_h.quo_rem(G1*G2)
    assert rem == 0
    delta = Matrix(G.padded_list(3) for G in (G1, G2, G3))
    assert delta.det() == 0
    return current_h, maps, split_P, split_Q


def construct_split_map(h, split_P, split_Q):
    coeff = h.padded_list(7)
    if coeff[1] == coeff[3] == coeff[5] == 0:
        c0, c2, c4, c6 = coeff[0], coeff[2], coeff[4], coeff[6]
        E1 = EllipticCurve([0, c4, 0, c2*c6, c0*c6**2])
        E2 = EllipticCurve([0, c2, 0, c4*c0, c6*c0**2])

        def map_over_field(U, V, field, roots):
            left_curve = E1.change_ring(field)
            right_curve = E2.change_ring(field)
            left = left_curve(0)
            right = right_curve(0)
            for root in roots:
                y = V(root)
                left += left_curve(c6*root**2, c6*y)
                right += right_curve(c0/root**2, c0*y/root**3)
            return left, right

        def descend_point(point, curve):
            if point.is_zero():
                return curve(0)
            coords = []
            for coordinate in (point[0], point[1]):
                lifted = coordinate.lift()
                if lifted.degree() > 0:
                    raise ValueError("split image did not descend to the base field")
                coords.append(h.base_ring()(lifted[0]))
            return curve(coords[0], coords[1])

        def split_map(D):
            U, V = D
            U = U.monic()
            V = V % U
            if U.degree() == 0:
                return E1(0), E2(0)
            roots = [root for root, multiplicity in U.roots()
                     for _ in range(multiplicity)]
            if len(roots) == U.degree():
                return map_over_field(U, V, h.base_ring(), roots)
            if U.degree() != 2 or not U.is_irreducible():
                raise ValueError("unsupported divisor in even splitting chart")
            extension = h.base_ring().extension(U, "r")
            r = extension.gen()
            roots_ext = [r, -extension(U[1]) - r]
            V_ext = V.change_ring(extension)
            left, right = map_over_field(
                U.change_ring(extension), V_ext, extension, roots_ext)
            return descend_point(left, E1), descend_point(right, E2)

        return (E1, E2), split_map

    K1 = split_P[0].monic()
    K2 = split_Q[0].monic()
    K3, rem = h.quo_rem(K1*K2)
    assert rem == 0
    for G1, G2, G3 in permutations((K1, K2, K3)):
        b1, a1, g1 = G1.list()
        b2, a2, g2 = G2.list()
        q = b1/g1 - b2/g2
        if q == 0:
            continue
        resultant = G1.monic().resultant(G2.monic())
        if resultant == 0 or not resultant.is_square():
            continue
        root = resultant.sqrt()
        for D in (root, -root):
            try:
                curves, split_map = FromJacToProd(G1, G2, G3, D/q)
                return curves, split_map
            except (ArithmeticError, ZeroDivisionError, ValueError):
                continue
    # Coordinate-independent complete fallback: enumerate all branch-point
    # permutations, construct the two invariant elliptic quotients, and select
    # the push-forward whose kernel is the requested maximal isotropic group.
    return construct_involution_split_map(h, split_P, split_Q)


def random_rational_divisors(h, seed=20261212, limit=5000):
    """Expected-polynomial sampler for rational degree-two divisors."""
    set_random_seed(seed)
    R = h.parent()
    x = R.gen()
    produced = 0
    attempts = 0
    while produced < limit:
        points = []
        while len(points) < 2:
            attempts += 1
            if attempts > 50*limit:
                raise ArithmeticError("rational-point sampler exceeded its budget")
            x0 = h.base_ring().random_element()
            if points and x0 == points[0][0]:
                continue
            value = h(x0)
            if not value.is_square():
                continue
            y0 = value.sqrt()
            if (produced + len(points)) & 1:
                y0 = -y0
            points.append((x0, y0))
        (x1, y1), (x2, y2) = points
        U = ((x - x1)*(x - x2)).monic()
        V = ((y2 - y1)/(x2 - x1))*(x - x1) + y1
        produced += 1
        yield U, V % U


def recover_kernel_image(h, jacobian_maps, split_map, target_curves,
                         torsion_order, cofactor, target_count,
                         odd_normalization=None):
    def evaluate_tuple(middle):
        for step in jacobian_maps:
            middle = step(middle)
        return split_map(middle)

    source_group = HyperellipticCurve(h).jacobian()(h.base_ring())
    zero = (target_curves[0](0), target_curves[1](0))
    images = {zero}
    tested = 0

    if odd_normalization is not None:
        retry = (ArithmeticError, ZeroDivisionError, ValueError, IndexError)
        for _ in range(5000):
            random_point = odd_normalization.uniform_random_point()
            torsion = cofactor*random_point
            assert torsion_order*torsion == odd_normalization.target_group(0)
            try:
                image = odd_normalization.evaluate_from_odd(
                    torsion, evaluate_tuple,
                    lambda left, right: (
                        left[0]-right[0], left[1]-right[1]),
                    retry_exceptions=retry)
            except retry:
                continue
            images.add(image)
            tested += 1
            if len(images) == target_count:
                return images, tested
        raise ArithmeticError(f"only recovered {len(images)} kernel points")

    for D in random_rational_divisors(h):
        with contextlib.redirect_stdout(io.StringIO()):
            torsion = cofactor*source_group([D[0], D[1]])
        if torsion[0] == 1 or torsion[0].degree() != 2:
            continue
        assert (torsion_order*torsion)[0] == 1
        try:
            image = evaluate_tuple((torsion[0], torsion[1]))
        except (ArithmeticError, ZeroDivisionError, ValueError, IndexError):
            continue
        images.add(image)
        tested += 1
        if len(images) == target_count:
            return images, tested
    raise ArithmeticError(f"only recovered {len(images)} kernel points")


def power_two_dlog(base, value, exponent):
    """Discrete log in a known cyclic group of order 2^exponent."""
    order = 2**exponent
    minus_one = base**(order//2)
    result = 0
    residual = value
    for bit_index in range(exponent):
        test = residual**(2**(exponent - bit_index - 1))
        if test == 1:
            bit = 0
        elif test == minus_one:
            bit = 1
        else:
            raise ValueError("pairing value is outside the expected 2-power group")
        if bit:
            result += 2**bit_index
            residual /= base**(2**bit_index)
    if residual != 1:
        raise ValueError("incomplete 2-power discrete logarithm")
    return result


def torsion_coordinates(point, basis, modulus):
    P, Q = basis
    exponent = modulus.nbits() - 1
    if modulus != 2**exponent:
        raise ValueError("modulus must be a power of two")
    zeta = P.weil_pairing(Q, modulus)
    if zeta**(modulus//2) == 1:
        raise ValueError("basis pairing is not primitive")
    x = power_two_dlog(zeta, point.weil_pairing(Q, modulus), exponent)
    y = power_two_dlog(zeta, P.weil_pairing(point, modulus), exponent)
    if x*P + y*Q != point:
        raise ValueError("pairing coordinates did not reconstruct the point")
    return x, y


def matrix_from_samples(subgroup, basis1, basis2, modulus):
    samples = []
    for left, right in subgroup:
        x = torsion_coordinates(left, basis1, modulus)
        y = torsion_coordinates(right, basis2, modulus)
        samples.append((x, y))
    ZN = Integers(modulus)
    identity = Matrix.identity(ZN, 2)
    for j in range(len(samples)):
        for k in range(j + 1, len(samples)):
            X = Matrix(ZN, 2, 2, [samples[j][0][0], samples[k][0][0],
                                  samples[j][0][1], samples[k][0][1]])
            if not X.det().is_unit():
                continue
            Y = Matrix(ZN, 2, 2, [samples[j][1][0], samples[k][1][0],
                                  samples[j][1][1], samples[k][1][1]])
            M = Y*X.inverse()
            if M.det() != -1 or not (identity - M).det().is_unit():
                continue
            if all(M*vector(ZN, x) == vector(ZN, y) for x, y in samples):
                return M
    return None


def recover_matrix_candidates(curves, public_bases, target_curves, subgroup,
                              torsion_order):
    E1, E2 = curves
    candidates = set()
    orientations = [
        (target_curves[0], target_curves[1], subgroup),
        (target_curves[1], target_curves[0], {(b, a) for a, b in subgroup}),
    ]
    for left_curve, right_curve, graph in orientations:
        if not left_curve.is_isomorphic(E1) or not right_curve.is_isomorphic(E2):
            continue
        for iso_left in left_curve.isomorphisms(E1):
            for iso_right in right_curve.isomorphisms(E2):
                transported = {(iso_left(a), iso_right(b)) for a, b in graph}
                M = matrix_from_samples(
                    transported, public_bases[0], public_bases[1], torsion_order)
                if M is not None:
                    candidates.add(tuple(int(v) for v in M.list()))
    return sorted(candidates)


def isomorphism_action_matrix(isomorphism, base_isomorphism, basis,
                              torsion_order):
    """Action of iso * base_iso^-1 on a public torsion basis."""
    ZN = Integers(torsion_order)
    inverse_base = ~base_isomorphism
    images = [isomorphism(inverse_base(point)) for point in basis]
    col1 = torsion_coordinates(images[0], basis, torsion_order)
    col2 = torsion_coordinates(images[1], basis, torsion_order)
    return Matrix(ZN, [[col1[0], col2[0]], [col1[1], col2[1]]])


def recover_matrix_candidates_fast(curves, public_bases, target_curves,
                                   subgroup, torsion_order):
    """Enumerate product isomorphisms with cached base-coordinate recovery."""
    E1, E2 = curves
    ZN = Integers(torsion_order)
    identity = Matrix.identity(ZN, 2)
    candidates = set()
    orientations = [
        (target_curves[0], target_curves[1], subgroup),
        (target_curves[1], target_curves[0], {(b, a) for a, b in subgroup}),
    ]
    for left_curve, right_curve, graph in orientations:
        if not left_curve.is_isomorphic(E1) or not right_curve.is_isomorphic(E2):
            continue
        left_isos = left_curve.isomorphisms(E1)
        right_isos = right_curve.isomorphisms(E2)
        base_left, base_right = left_isos[0], right_isos[0]
        base_graph = {(base_left(a), base_right(b)) for a, b in graph}
        base_matrix = matrix_from_samples(
            base_graph, public_bases[0], public_bases[1], torsion_order)
        if base_matrix is None:
            continue
        left_actions = [isomorphism_action_matrix(
            iso, base_left, public_bases[0], torsion_order) for iso in left_isos]
        right_actions = [isomorphism_action_matrix(
            iso, base_right, public_bases[1], torsion_order) for iso in right_isos]
        for A_left in left_actions:
            for A_right in right_actions:
                M = A_right*base_matrix*A_left.inverse()
                if M.det() == -1 and (identity - M).det().is_unit():
                    candidates.add(tuple(int(v) for v in M.list()))
    return sorted(candidates)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--attack-only", action="store_true")
    args = parser.parse_args()
    if args.attack_only:
        p, curves, basis1, basis2, h, D_P, D_Q = public_fixture()
        secret = None
    else:
        p, curves, basis1, basis2 = setup()
        secret, h, D_P, D_Q = generate_public_instance(curves, basis1, basis2)
    h_mid, jacobian_maps, split_P, split_Q = recover_dual_chain_power_of_two(
        h, D_P, D_Q, 2)
    target_curves, split_map = construct_split_map(h_mid, split_P, split_Q)
    recovered_kernel, samples = recover_kernel_image(
        h, jacobian_maps, split_map, target_curves,
        torsion_order=4, cofactor=(p + 1)//4, target_count=8)
    candidates = recover_matrix_candidates(
        curves, (basis1, basis2), target_curves, recovered_kernel, 4)
    if secret is not None:
        secret_tuple = tuple(int(v) for v in secret.list())
        assert secret_tuple in candidates
    print(f"field: GF({p}^2), N=4")
    print(f"public curve degree: {h.degree()}")
    print(f"dual intermediate degree: {h_mid.degree()}")
    print(f"public dual kernel generators doubled to 2-torsion: yes")
    print(f"last kernel is a splitting: yes")
    print(f"recovered kernel samples: {len(recovered_kernel)}")
    print(f"torsion samples evaluated: {samples}")
    if secret is not None:
        print(f"secret matrix (test oracle): {secret_tuple}")
    print(f"candidate matrices ({len(candidates)}): {candidates}")
    print("RECOVERY_N4_OK")


if __name__ == "__main__" and not globals().get("HGIDH_LIBRARY_MODE", False):
    main()
