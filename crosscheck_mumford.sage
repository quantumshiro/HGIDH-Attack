"""Mumford/product side of the independent theta cross-check fixture."""

from pathlib import Path
from sage.all import GF, ZZ, EllipticCurve, Integers, Matrix, PolynomialRing, set_random_seed

ROOT = Path(__file__).resolve().parent
MIXED_CHAIN_LIBRARY_MODE = True
load(str(ROOT / "mixed_ppas_chain.sage"))

set_random_seed(20261212)
p = 47
Fp = GF(p)
R = PolynomialRing(Fp, "T")
T = R.gen()
F = GF(p**2, name="i", modulus=T**2+1)
E = EllipticCurve(F, [0, 0, 0, 1, 0])
E.set_order((p+1)**2, num_checks=0)
P, Q = _two_power_basis(E, 4, 3)
M = Matrix(Integers(16), [[0, 3], [11, 10]])
alpha_P = ZZ(M[0, 0])*P + ZZ(M[1, 0])*Q
alpha_Q = ZZ(M[0, 1])*P + ZZ(M[1, 1])*Q

# Twice the order-16 generators define the first three stages of the same
# order-16 kernel.  Those stages end at the strict intermediate Product.
K1 = (2*P, 2*alpha_P)
K2 = (2*Q, 2*alpha_Q)
state = ProductState((E, E))
chain = MixedPPASChain.from_power_kernel(state, (K1, K2), 3)
assert chain.state_kinds == [
    "Product", "Jacobian", "Jacobian", "Product"]
assert chain.current_state.is_zero(chain.evaluate(K1))
assert chain.current_state.is_zero(chain.evaluate(K2))

invariants = sorted(str(curve.j_invariant())
                    for curve in chain.current_state.curves)
print("MODEL=mumford")
print("KINDS=" + ",".join(chain.state_kinds))
print("J=" + "|".join(invariants))
print("KERNEL_KILLED=true")
