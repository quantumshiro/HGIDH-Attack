"""Exact uniform sampler for odd-degree genus-2 Jacobians.

For a squarefree model y^2 = f(x), deg(f) = 5, every rational Jacobian
point has a unique reduced Mumford pair (u, v).  Padding the at most four
solutions v for every monic u of degree at most two to four slots gives an
exact rejection sampler.

This module is intentionally separate from the HGIDH attack until every
intermediate public Jacobian is accompanied by an explicit conversion to an
odd-degree model and a conversion for evaluated points.
"""

from sage.all import GF, HyperellipticCurve, PolynomialRing, QQ, ZZ


def field_square_roots(value):
    """Return every square root in an odd-characteristic finite field."""
    if value == 0:
        return [value]
    if not value.is_square():
        return []
    root = value.sqrt()
    return [root, -root]


def mumford_v_solutions(f, u):
    """Return all v with deg(v) < deg(u) and v^2 = f modulo u.

    The input u must be monic of degree at most two.  No extension field is
    constructed: for degree two we eliminate the linear coefficient problem
    to one quadratic equation over the base field.
    """
    ring = f.parent()
    field = ring.base_ring()
    x = ring.gen()
    u = ring(u)
    if not u.is_monic() or u.degree() > 2:
        raise ValueError("u must be monic of degree at most two")

    if u.degree() == 0:
        return [ring.zero()]

    if u.degree() == 1:
        root = -u[0]
        return [ring(value) for value in field_square_roots(f(root))]

    # Write u=x^2+s*x+t and f mod u=c1*x+c0.  For v=b1*x+b0,
    # comparison modulo u gives
    #   b0^2-t*b1^2=c0,  2*b0*b1-s*b1^2=c1.
    s = u[1]
    t = u[0]
    remainder = f % u
    c0 = remainder[0]
    c1 = remainder[1] if remainder.degree() >= 1 else field.zero()
    candidates = []

    def add_if_valid(v):
        v = ring(v)
        if v.degree() >= 2 or (v*v - f) % u != 0:
            return
        if v not in candidates:
            candidates.append(v)

    # The b1=0 branch is possible only when c1=0.
    if c1 == 0:
        for b0 in field_square_roots(c0):
            add_if_valid(b0)

    zring = PolynomialRing(field, "z")
    z = zring.gen()
    equation = ((s*s - 4*t)*z*z
                + (2*s*c1 - 4*c0)*z
                + c1*c1)
    if equation == 0:
        raise ArithmeticError("squarefree f produced an identically zero equation")
    for z0 in equation.roots(multiplicities=False):
        if z0 == 0:
            continue
        for b1 in field_square_roots(z0):
            b0 = (c1 + s*z0)/(2*b1)
            add_if_valid(b1*x + b0)

    if len(candidates) > 4:
        raise AssertionError("more than four square roots modulo a quadratic")
    candidates.sort(key=lambda v: tuple(repr(c) for c in v.padded_list(2)))
    return candidates


def uniform_random_mumford_pair(f, return_attempts=False):
    """Sample an exactly uniform reduced Mumford pair for J(y^2=f)."""
    if f.degree() != 5 or not f.is_squarefree():
        raise ValueError("f must be squarefree of degree five")
    ring = f.parent()
    field = ring.base_ring()
    x = ring.gen()
    cardinality = ZZ(field.cardinality())
    number_of_u = 1 + cardinality + cardinality**2
    attempts = 0

    while True:
        attempts += 1
        bucket = ZZ.random_element(number_of_u)
        if bucket == 0:
            u = ring.one()
        elif bucket < 1 + cardinality:
            u = x + field.random_element()
        else:
            u = x*x + field.random_element()*x + field.random_element()

        solutions = mumford_v_solutions(f, u)
        slot = ZZ.random_element(4)
        if slot >= len(solutions):
            continue
        result = (u, solutions[slot])
        if return_attempts:
            return result, attempts
        return result


def uniform_random_jacobian_point(group, f, return_attempts=False):
    """Sample a rational Jacobian point using exact Mumford rejection."""
    pair, attempts = uniform_random_mumford_pair(f, return_attempts=True)
    point = group([pair[0], pair[1]])
    if return_attempts:
        return point, attempts
    return point


def exhaustive_pair_count(f):
    """Count valid pairs; intended only for small-field self-tests."""
    ring = f.parent()
    field = ring.base_ring()
    x = ring.gen()
    total = len(mumford_v_solutions(f, ring.one()))
    for a0 in field:
        total += len(mumford_v_solutions(f, x + a0))
    for a1 in field:
        for a0 in field:
            total += len(mumford_v_solutions(f, x*x + a1*x + a0))
    return ZZ(total)


def self_test():
    test_vectors = []

    field = GF(11)
    ring = PolynomialRing(field, "x")
    x = ring.gen()
    test_vectors.append(("GF(11)", x**5 + x + 1, 256))

    field2 = GF(7**2, name="i")
    ring2 = PolynomialRing(field2, "X")
    X = ring2.gen()
    test_vectors.append(("GF(7^2)", X**5 + X**2 + 1, 64))

    for label, f, sample_count in test_vectors:
        field = f.base_ring()
        curve = HyperellipticCurve(f)
        group = curve.jacobian()(field)
        valid_pairs = exhaustive_pair_count(f)
        jacobian_order = ZZ(curve.zeta_function().numerator()(1))
        assert valid_pairs == jacobian_order

        attempts = 0
        for _ in range(sample_count):
            point, used = uniform_random_jacobian_point(
                group, f, return_attempts=True)
            attempts += used
            assert point in group

        q = ZZ(field.cardinality())
        exact_acceptance = QQ(jacobian_order)/(4*(1 + q + q*q))
        print(f"{label} valid Mumford pairs: {valid_pairs}")
        print(f"{label} Jacobian order: {jacobian_order}")
        print(f"{label} exact acceptance probability: {exact_acceptance}")
        print(f"{label} sampled {sample_count} points in {attempts} attempts")
    print("UNIFORM_MUMFORD_SAMPLER_OK")


if (__name__ == "__main__"
        and not globals().get("UNIFORM_MUMFORD_LIBRARY_MODE", False)):
    self_test()
