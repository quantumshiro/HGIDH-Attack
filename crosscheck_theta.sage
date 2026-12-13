"""Official theta implementation side of the independent cross-check."""

import sys
from pathlib import Path
from sage.all import GF, ZZ, EllipticCurve, Integers, Matrix, PolynomialRing, set_random_seed

ROOT = Path(__file__).resolve().parent
THETA = ROOT / "vendor" / "two-isogenies" / "Theta-SageMath"
sys.path.insert(0, str(THETA))

from theta_structures.couple_point import CouplePoint
from theta_isogenies.product_isogeny_sqrt import EllipticProductIsogenySqrt


def two_power_basis(E, exponent, cofactor):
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


set_random_seed(20261212)
p = 47
Fp = GF(p)
R = PolynomialRing(Fp, "T")
T = R.gen()
F = GF(p**2, name="i", modulus=T**2+1)
E = EllipticCurve(F, [0, 0, 0, 1, 0])
E.set_order((p+1)**2, num_checks=0)
P, Q = two_power_basis(E, 4, 3)
M = Matrix(Integers(16), [[0, 3], [11, 10]])
alpha_P = ZZ(M[0, 0])*P + ZZ(M[1, 0])*Q
alpha_Q = ZZ(M[0, 1])*P + ZZ(M[1, 1])*Q
K1 = CouplePoint(2*P, 2*alpha_P)
K2 = CouplePoint(2*Q, 2*alpha_Q)

Phi = EllipticProductIsogenySqrt((K1, K2), 3)
image1 = Phi(K1)
image2 = Phi(K2)
assert all(point.is_zero() for point in image1.points())
assert all(point.is_zero() for point in image2.points())
invariants = sorted(str(curve.j_invariant()) for curve in Phi.codomain())
print("MODEL=theta")
print("J=" + "|".join(invariants))
print("KERNEL_KILLED=true")
