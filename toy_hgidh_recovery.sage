"""Toy HGIDH kernel recovery for N=2 on a self-generated instance.

This script exercises the actual genus-2 gluing and splitting formulae.  It is
deliberately fixed to a tiny public parameter and generates its own secret.
"""

import sys
import argparse
from itertools import permutations
from pathlib import Path

from sage.all import GF, PolynomialRing, EllipticCurve, Matrix


ROOT = Path(__file__).resolve().parent
FESTA = ROOT / "vendor" / "FESTA-SageMath"
sys.path.insert(0, str(FESTA))

from richelot_isogenies.richelot_isogenies import FromProdToJac, FromJacToProd


def setup():
    p = 11
    Fp = GF(p)
    T = PolynomialRing(Fp, "T")
    t = T.gen()
    F = GF(p**2, name="i", modulus=t**2 + 1)
    i = F.gen()
    E1 = EllipticCurve(F, [0, 0, 0, 1, 0])
    # A public isomorphic Montgomery model prevents the compact gluing formula
    # from hitting a singular normal form when both factors use A=0.
    E2 = EllipticCurve(F, [0, i, 0, 1, 0])
    assert E1.is_isomorphic(E2)
    iso = E1.isomorphism_to(E2)
    P1, Q1 = E1(0, 0), E1(i, 0)
    P2, Q2 = iso(P1), iso(Q1)
    assert all(T.order() == 2 for T in (P1, Q1, P2, Q2))
    return p, F, (E1, E2), (P1, Q1), (P2, Q2)


def public_fixture():
    """A serialized public instance.  No secret or secret-kernel input."""
    p, F, curves, basis1, basis2 = setup()
    i = F.gen()
    R = PolynomialRing(F, "x", implementation="generic")
    x = R.gen()
    h = 2*i*x**6 + i*x**4 + 7*i*x**2 + 4*i
    D_P = (x**2 + 7, R(0))
    D_Q = (x**2 + 8, R(0))
    return p, curves, basis1, basis2, h, D_P, D_Q


def generate_public_key(E1, E2, P1, Q1, public_basis2):
    """Choose the first non-degenerate normal form among equivalent bases."""
    P2_public, Q2_public = public_basis2
    matrices = [Matrix(GF(2), [[0, 1], [1, 1]]),
                Matrix(GF(2), [[1, 1], [1, 0]])]
    nonzero2 = [P2_public, Q2_public, P2_public + Q2_public]
    failures = []
    for P2 in nonzero2:
        for Q2 in nonzero2:
            if P2 == Q2:
                continue
            for secret in matrices:
                alpha_P = int(secret[0,0])*P2 + int(secret[1,0])*Q2
                alpha_Q = int(secret[0,1])*P2 + int(secret[1,1])*Q2
                try:
                    h, phi = FromProdToJac(P1, Q1, alpha_P, alpha_Q)
                except (ZeroDivisionError, ValueError) as error:
                    failures.append(type(error).__name__)
                    continue
                if not h.is_squarefree():
                    failures.append("singular-curve")
                    continue
                D_P = phi((P1, P2))
                D_Q = phi((Q1, Q2))
                if D_P is None or D_Q is None:
                    failures.append("none")
                    continue
                if D_P[1] != 0 or D_Q[1] != 0 or D_P[0] == D_Q[0]:
                    failures.append("public-shape")
                    continue
                if h % (D_P[0] * D_Q[0]) != 0:
                    failures.append("not-kernel")
                    continue
                return (P1, Q1), (P2, Q2), secret, h, D_P, D_Q
    raise RuntimeError(f"no non-degenerate gluing normal form found: {failures}")


def splitting_data_from_public(h, D_P, D_Q):
    """Rebuild the public-kernel splitting map, including its 2-torsion action."""
    R = h.parent()
    x = R.gen()
    K1 = D_P[0].monic()
    K2 = D_Q[0].monic()
    K3, rem = h.quo_rem(K1 * K2)
    assert rem == 0

    # The gluing normal form in this experiment is already even.  Its two
    # elliptic quotients are visible from X=x^2 and X=1/x^2.  Handling this
    # chart directly also covers the r=0 case omitted by FromJacToProd.
    coeff = h.padded_list(7)
    if coeff[1] == coeff[3] == coeff[5] == 0:
        c0, c2, c4, c6 = coeff[0], coeff[2], coeff[4], coeff[6]
        E1 = EllipticCurve([0, c4, 0, c2*c6, c0*c6**2])
        E2 = EllipticCurve([0, c2, 0, c4*c0, c6*c0**2])

        def map_two_torsion_even(U):
            roots = [root for root, multiplicity in U.roots()
                     for _ in range(multiplicity)]
            assert len(roots) == 2
            left = E1(0)
            right = E2(0)
            for root in roots:
                left += E1(c6*root**2, 0)
                right += E2(c0/root**2, 0)
            return left, right

        return (E1, E2), map_two_torsion_even

    # This is the public quadratic splitting.  Its singular determinant is the
    # exact condition for a Jacobian-to-product Richelot isogeny.
    delta = Matrix(G.padded_list(3) for G in (K1, K2, K3))
    assert delta.det() == 0

    # The compact splitting chart is not complete.  Select a permutation whose
    # denominators and output models are regular.
    selected = None
    chart_diagnostics = []
    for G1, G2, G3 in permutations((K1, K2, K3)):
        b1_try, a1_try, g1_try = G1.list()
        b2_try, a2_try, g2_try = G2.list()
        q_try = b1_try/g1_try - b2_try/g2_try
        if q_try == 0:
            chart_diagnostics.append(("q=0", str(G1), str(G2)))
            continue
        resultant_try = G1.monic().resultant(G2.monic())
        if resultant_try == 0 or not resultant_try.is_square():
            chart_diagnostics.append(("bad-resultant", str(resultant_try)))
            continue
        D_try = resultant_try.sqrt()
        for D_sign in (D_try, -D_try):
            try:
                reference_curves, _ = FromJacToProd(G1, G2, G3, D_sign/q_try)
            except (ZeroDivisionError, ArithmeticError) as error:
                chart_diagnostics.append((type(error).__name__, str(q_try), str(resultant_try), str(D_sign)))
                continue
            selected = (G1, G2, G3, reference_curves, D_sign)
            break
        if selected is not None:
            break
    if selected is None:
        raise ArithmeticError(f"all six splitting charts were singular: {chart_diagnostics}")
    G1, G2, G3, reference_curves, selected_D = selected

    normalized = []
    scales = []
    for G in (G1, G2, G3):
        b, a, g = G.list()
        normalized.append((b / g, a / g))
        scales.append(g)
    (b1, a1), (b2, a2), (b3, a3) = normalized
    g1, g2, g3 = scales

    r = a1 - a2
    q = b1 - b2
    resultant = G1.monic().resultant(G2.monic())
    D = selected_D
    assert D**2 == resultant
    # Either square-root sign gives an isomorphic product and is retained as an
    # explicit source of list ambiguity.
    u_map = R([-(q + D), q - D])
    v_map = R([r, -r])

    DD = D**2
    X = 2 * DD
    product_scale = g1 * g2 * g3
    Y1 = D * (2*q - a1*r)
    Y2 = D * (2*q - a2*r)
    Y3 = D * (2*q - a3*r)
    beta1 = product_scale * (X - Y1)
    beta2 = X - Y2
    beta3 = X - Y3
    gamma1 = product_scale * (X + Y1)
    gamma2 = X + Y2
    gamma3 = X + Y3
    beta123 = beta1 * beta2 * beta3
    gamma123 = gamma1 * gamma2 * gamma3
    bg123 = beta123 * gamma123
    c3 = beta123
    c2 = beta2*beta3*gamma1 + beta1*beta3*gamma2 + beta1*beta2*gamma3
    c1 = beta3*gamma1*gamma2 + beta2*gamma1*gamma3 + beta1*gamma2*gamma3
    c0 = gamma123
    E1_poly = R([c0, c1, c2, c3])
    E2_poly = E1_poly.reverse()
    E1 = EllipticCurve([0, c2, 0, beta123*c1, beta123*bg123])
    E2 = EllipticCurve([0, c1, 0, gamma123*c2, gamma123*bg123])
    assert E1 == reference_curves[0] and E2 == reference_curves[1]

    def map_two_torsion(U):
        """Evaluate the splitting map on (U,0), avoiding its generic 0/0."""
        U_h = U[0] * v_map**2 + U[1] * u_map*v_map + U[2] * u_map**2
        s = -U_h[1] / U_h[2]
        prod = U_h[0] / U_h[2]

        U1 = x**2 - (s**2 - 2*prod)*x + prod**2
        quotient1, rem1 = E1_poly.quo_rem(U1)
        assert rem1 == 0 and quotient1.degree() == 1
        x1_raw = -quotient1[0] / quotient1[1]
        image1 = E1(beta123*x1_raw, 0)

        U2 = x**2 - (s**2 - 2*prod)/(prod**2)*x + 1/(prod**2)
        quotient2, rem2 = E2_poly.quo_rem(U2)
        assert rem2 == 0 and quotient2.degree() == 1
        x2_raw = -quotient2[0] / quotient2[1]
        image2 = E2(gamma123*x2_raw, 0)
        return image1, image2

    return (E1, E2), map_two_torsion


def jacobian_two_torsion(h):
    """The 15 nonzero classes represented by unordered pairs of roots."""
    R = h.parent()
    x = R.gen()
    roots = [root for root, multiplicity in h.roots() for _ in range(multiplicity)]
    assert len(roots) == 6 and len(set(roots)) == 6
    return [((x-roots[i])*(x-roots[j])).monic()
            for i in range(6) for j in range(i+1, 6)]


def coordinates_2torsion(point, P, Q):
    for a in range(2):
        for b in range(2):
            if a*P + b*Q == point:
                return (a, b)
    raise ValueError("point is outside the supplied 2-torsion basis")


def graph_matrix(image_subgroup, left_basis, right_basis):
    """Return M when a four-element subgroup is {(x,Mx)}."""
    mapping = {}
    for left, right in image_subgroup:
        mapping[coordinates_2torsion(left, *left_basis)] = coordinates_2torsion(right, *right_basis)
    if set(mapping) != {(0,0), (1,0), (0,1), (1,1)}:
        return None
    col1 = mapping[(1,0)]
    col2 = mapping[(0,1)]
    M = Matrix(GF(2), [[col1[0], col2[0]], [col1[1], col2[1]]])
    identity = Matrix.identity(GF(2), 2)
    if M.det() == 0 or (identity - M).det() == 0:
        return None
    return M


def recover_candidates(E1, E2, basis1, basis2, h, D_P, D_Q):
    (E_left, E_right), split = splitting_data_from_public(h, D_P, D_Q)
    K1 = D_P[0].monic()
    K2 = D_Q[0].monic()
    K3 = (h // (K1*K2)).monic()
    zero = (E_left(0), E_right(0))
    assert split(K1) == split(K2) == split(K3) == zero
    images = {(E_left(0), E_right(0))}
    for U in jacobian_two_torsion(h):
        images.add(split(U))
    assert len(images) == 4

    # The splitting formula recovers the target product only up to factor
    # isomorphisms and exchange.  Enumerate those choices and keep graph kernels.
    candidates = set()
    orientations = [(E_left, E_right, images),
                    (E_right, E_left, {(b, a) for a, b in images})]
    for left_curve, right_curve, subgroup in orientations:
        for iso_left in left_curve.isomorphisms(E1):
            for iso_right in right_curve.isomorphisms(E2):
                transported = {(iso_left(a), iso_right(b)) for a, b in subgroup}
                M = graph_matrix(transported, basis1, basis2)
                if M is not None:
                    candidates.add(tuple(int(v) for v in M.list()))
    return sorted(candidates), (E_left, E_right), images


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--attack-only", action="store_true",
                        help="recover from the embedded public fixture only")
    args = parser.parse_args()

    if args.attack_only:
        p, (E1, E2), basis1, basis2, h, D_P, D_Q = public_fixture()
        secret = None
    else:
        p, F, (E1, E2), public_basis1, public_basis2 = setup()
        P, Q = public_basis1
        basis1, basis2, secret, h, D_P, D_Q = generate_public_key(
            E1, E2, P, Q, public_basis2)
    candidates, codomain, recovered_kernel = recover_candidates(
        E1, E2, basis1, basis2, h, D_P, D_Q)
    if secret is not None:
        secret_tuple = tuple(int(v) for v in secret.list())
        assert secret_tuple in candidates

    print(f"field: GF({p}^2), N=2")
    print(f"public curve: y^2 = {h}")
    print(f"public D_P: ({D_P[0]}, {D_P[1]})")
    print(f"public D_Q: ({D_Q[0]}, {D_Q[1]})")
    print(f"recovered split factors: {codomain[0].a_invariants()} | {codomain[1].a_invariants()}")
    print(f"recovered image subgroup size: {len(recovered_kernel)}")
    if secret is not None:
        print(f"secret matrix (test oracle): {secret_tuple}")
    print(f"candidate matrices ({len(candidates)}): {candidates}")
    print("RECOVERY_OK")


if __name__ == "__main__":
    main()
