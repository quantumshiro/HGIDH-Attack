"""HGIDH recovery experiment at paper-scale exponents.

The paper specifies exponents and approximate bit lengths, but no concrete
primes or torsion bases.  This file constructs compatible deterministic
instances and runs public-only recovery against them.
"""

import argparse
import json
import time
from pathlib import Path

from sage.all import (
    GF, PolynomialRing, EllipticCurve, Matrix, Integers, set_random_seed)


HGIDH_LIBRARY_MODE = True
load("toy_hgidh_recovery_n4.sage")
ODD_NORMALIZATION_LIBRARY_MODE = True
load("odd_degree_normalization.sage")
MIXED_CHAIN_LIBRARY_MODE = True
load("mixed_ppas_chain.sage")


PARAMETERS = {
    "I": {"a": 430, "lambda": 128, "f": 533, "paper_bits": 434},
    "III": {"a": 600, "lambda": 192, "f": 293, "paper_bits": 610},
    "V": {"a": 740, "lambda": 256, "f": 1065, "paper_bits": 751},
    "toy": {"a": 4, "lambda": 8, "f": 3, "paper_bits": 6},
}


def build_field_and_curves(a, f):
    p = 2**a*f - 1
    if not p.is_prime():
        raise ValueError(f"2^{a}*{f}-1 is not prime")
    Fp = GF(p)
    T = PolynomialRing(Fp, "T")
    t = T.gen()
    F = GF(p**2, name="i", modulus=t**2 + 1)
    E1 = EllipticCurve(F, [0, 0, 0, 1, 0])
    A2 = (F(9)/2).sqrt()
    E2 = EllipticCurve(F, [0, A2, 0, 1, 0])
    E1.set_order((p + 1)**2, num_checks=0)
    E2.set_order((p + 1)**2, num_checks=0)
    return p, F, E1, E2


def exact_two_power_order(P, a):
    return not P.is_zero() and not ((2**(a - 1))*P).is_zero()


def torsion_basis(E, a, cofactor):
    N = 2**a
    while True:
        P = cofactor*E.random_point()
        if exact_two_power_order(P, a):
            break
    while True:
        Q = cofactor*E.random_point()
        if not exact_two_power_order(Q, a):
            continue
        zeta = P.weil_pairing(Q, N)
        if zeta**(N//2) != 1:
            return P, Q


def public_bases(E1, E2, a, f):
    P1, Q1 = torsion_basis(E1, a, f)
    iso = E1.isomorphism_to(E2)
    R2, S2 = iso(P1), iso(Q1)
    return (P1, Q1), (R2, S2)


def determinant_one_basis_changes(N):
    ZN = Integers(N)
    S = Matrix(ZN, [[0, -1], [1, 0]])
    T = Matrix(ZN, [[1, 1], [0, 1]])
    words = [Matrix.identity(ZN, 2), S, T, S*T, T*S, S*T*S]
    unique = []
    reductions = set()
    for C in words:
        reduced = tuple(int(v) % 2 for v in C.list())
        if reduced not in reductions:
            reductions.add(reduced)
            unique.append(C)
    assert len(unique) == 6 and all(C.det() == 1 for C in unique)
    return unique


def random_secret_lift(secret_mod2, N):
    """Sample a full-width lift with determinant -1 and prescribed mod-2 part."""
    ZN = Integers(N)

    def random_parity(parity):
        while True:
            value = ZN.random_element()
            if int(value) % 2 == parity:
                return value

    standard = Matrix(GF(2), [[0, 1], [1, 1]])
    inverse_standard = Matrix(GF(2), [[1, 1], [1, 0]])
    if secret_mod2 == standard:
        s11 = random_parity(0)
        s12 = random_parity(1)
        s22 = random_parity(1)
        s21 = (s11*s22 + 1)*s12.inverse_of_unit()
        secret = Matrix(ZN, [[s11, s12], [s21, s22]])
    elif secret_mod2 == inverse_standard:
        s11 = random_parity(1)
        s12 = random_parity(1)
        s21 = random_parity(1)
        s22 = (s12*s21 - 1)*s11.inverse_of_unit()
        secret = Matrix(ZN, [[s11, s12], [s21, s22]])
    else:
        raise AssertionError(f"unexpected admissible mod-2 matrix {secret_mod2}")
    assert secret.det() == -1
    assert Matrix(GF(2), 2, 2, [int(v) % 2 for v in secret.list()]) == secret_mod2
    assert (Matrix.identity(ZN, 2) - secret).det().is_unit()
    return secret


def forward_public_key(curves, internal_bases, a, progress=25,
                       secret_profile="simple"):
    E1, E2 = curves
    (P1, Q1), (R2, S2) = internal_bases
    N = 2**a
    ZN = Integers(N)
    scale = 2**(a - 1)
    h, glue = FromProdToJac(scale*P1, scale*Q1, scale*R2, scale*S2)
    actual_mod2 = gluing_kernel_matrix(
        h, glue, (scale*P1, scale*Q1), (scale*R2, scale*S2))

    chosen = None
    I2 = Matrix.identity(GF(2), 2)
    for C in determinant_one_basis_changes(N):
        C2 = Matrix(GF(2), 2, 2, [int(v) % 2 for v in C.list()])
        candidate_mod2 = C2.inverse()*actual_mod2
        if (I2 - candidate_mod2).det() != 0:
            chosen = C, candidate_mod2
            break
    if chosen is None:
        raise AssertionError("could not normalize the public diagonal")
    C, secret_mod2 = chosen
    P2 = int(C[0, 0])*R2 + int(C[1, 0])*S2
    Q2 = int(C[0, 1])*R2 + int(C[1, 1])*S2
    assert P1.weil_pairing(Q1, N) == P2.weil_pairing(Q2, N)

    standard = Matrix(GF(2), [[0, 1], [1, 1]])
    inverse_standard = Matrix(GF(2), [[1, 1], [1, 0]])
    max_attempts = 64 if secret_profile == "random" else 1
    for attempt in range(1, max_attempts + 1):
        if secret_profile == "random":
            secret = random_secret_lift(secret_mod2, N)
        elif secret_mod2 == standard:
            secret = Matrix(ZN, [[0, 1], [1, 1]])
        elif secret_mod2 == inverse_standard:
            secret = Matrix(ZN, [[1, 1], [1, 0]])
        else:
            raise AssertionError(
                f"unexpected admissible mod-2 matrix {secret_mod2}")
        try:
            current_h = h
            alpha_P = matrix_action(secret, P2, Q2, 0)
            alpha_Q = matrix_action(secret, P2, Q2, 1)
            assert is_zero_divisor(
                current_h, evaluate_glue_safe(
                    current_h, glue, (scale*P1, scale*alpha_P)))
            assert is_zero_divisor(
                current_h, evaluate_glue_safe(
                    current_h, glue, (scale*Q1, scale*alpha_Q)))

            kernel_P = evaluate_glue_safe(
                current_h, glue, (P1, alpha_P))
            kernel_Q = evaluate_glue_safe(
                current_h, glue, (Q1, alpha_Q))
            public_P = evaluate_glue_safe(current_h, glue, (P1, P2))
            public_Q = evaluate_glue_safe(current_h, glue, (Q1, Q2))

            start = time.monotonic()
            for completed, remaining in enumerate(
                    range(a - 1, 0, -1), start=1):
                step_kernel_P = repeated_double(
                    current_h, kernel_P, remaining - 1)
                step_kernel_Q = repeated_double(
                    current_h, kernel_Q, remaining - 1)
                current_h, step = FromJacToJacSafe(
                    current_h, step_kernel_P, step_kernel_Q)
                kernel_P, kernel_Q = step(kernel_P), step(kernel_Q)
                public_P, public_Q = step(public_P), step(public_Q)
                if completed % progress == 0 or remaining == 1:
                    elapsed = time.monotonic() - start
                    print(
                        f"GEN {completed}/{a-1} elapsed={elapsed:.1f}s",
                        flush=True)
            if attempt > 1:
                print(f"GEN_ACCEPTED_AFTER_{attempt}_ATTEMPTS", flush=True)
            return (
                secret, current_h, public_P, public_Q,
                ((P1, Q1), (P2, Q2)))
        except (ArithmeticError, AssertionError, ValueError, ZeroDivisionError,
                IndexError):
            if secret_profile != "random":
                raise
            print(f"GEN_RETRY_{attempt}", flush=True)
    raise ArithmeticError("could not sample a regular random-secret chain")


def forward_public_key_from_candidate(curves, public_bases, a, candidate,
                                      progress=0):
    """Regenerate the public tuple from one recovered secret-matrix candidate.

    This function receives only public system parameters/bases and a candidate
    produced by the attack.  It is deliberately independent of the generation
    oracle used by ``forward_public_key``.
    """
    (P1, Q1), (P2, Q2) = public_bases
    N = 2**a
    ZN = Integers(N)
    secret = Matrix(ZN, 2, 2, candidate)
    alpha_P = matrix_action(secret, P2, Q2, 0)
    alpha_Q = matrix_action(secret, P2, Q2, 1)
    scale = 2**(a - 1)

    h, glue = FromProdToJac(
        scale*P1, scale*Q1, scale*alpha_P, scale*alpha_Q)
    kernel_P = evaluate_glue_safe(h, glue, (P1, alpha_P))
    kernel_Q = evaluate_glue_safe(h, glue, (Q1, alpha_Q))
    public_P = evaluate_glue_safe(h, glue, (P1, P2))
    public_Q = evaluate_glue_safe(h, glue, (Q1, Q2))

    started = time.monotonic()
    for completed, remaining in enumerate(range(a - 1, 0, -1), start=1):
        step_kernel_P = repeated_double(h, kernel_P, remaining - 1)
        step_kernel_Q = repeated_double(h, kernel_Q, remaining - 1)
        h, step = FromJacToJacSafe(h, step_kernel_P, step_kernel_Q)
        kernel_P, kernel_Q = step(kernel_P), step(kernel_Q)
        public_P, public_Q = step(public_P), step(public_Q)
        if progress and (completed % progress == 0 or remaining == 1):
            elapsed = time.monotonic() - started
            print(
                f"VERIFY {completed}/{a-1} elapsed={elapsed:.1f}s",
                flush=True)
    return h, public_P, public_Q


def exact_public_tuple_equal(left, right):
    h_left, p_left, q_left = left
    h_right, p_right, q_right = right
    return h_left == h_right and p_left == p_right and q_left == q_right


def exhaustive_candidate_filter(curves, public_bases, a, candidates,
                                public_tuple, progress=0):
    """Try every constant-size candidate and retain exact public-key matches."""
    matches = []
    failures = []
    for index, candidate in enumerate(candidates, start=1):
        started = time.monotonic()
        try:
            regenerated = forward_public_key_from_candidate(
                curves, public_bases, a, candidate, progress=progress)
            matched = exact_public_tuple_equal(regenerated, public_tuple)
        except (ArithmeticError, AssertionError, ValueError, ZeroDivisionError,
                IndexError) as error:
            matched = False
            failures.append({
                "candidate": int(index),
                "error": type(error).__name__,
            })
        print(json.dumps({
            "candidate": int(index),
            "public_key_match": bool(matched),
            "elapsed_seconds": float(time.monotonic() - started),
        }), flush=True)
        if matched:
            matches.append(candidate)
    return matches, failures


def recover_dual_logged(h, D_P, D_Q, a, progress=25):
    maps = []
    current_P, current_Q = D_P, D_Q
    start = time.monotonic()
    for completed, remaining in enumerate(range(a, 1, -1), start=1):
        kernel_P = repeated_double(h, current_P, remaining - 1)
        kernel_Q = repeated_double(h, current_Q, remaining - 1)
        h, step = FromJacToJacSafe(h, kernel_P, kernel_Q)
        current_P, current_Q = step(current_P), step(current_Q)
        maps.append(step)
        if completed % progress == 0 or remaining == 2:
            elapsed = time.monotonic() - start
            print(f"ATTACK {completed}/{a-1} elapsed={elapsed:.1f}s", flush=True)
    return h, maps, current_P, current_Q


def run_level(name, sample_count, exhaustive=False, secret_profile="simple"):
    params = PARAMETERS[name]
    a, f = params["a"], params["f"]
    set_random_seed(20261212 + a)
    started = time.monotonic()
    p, F, E1, E2 = build_field_and_curves(a, f)
    print(json.dumps({
        "level": name,
        "a": int(a),
        "N_bits": int(a + 1),
        "f": int(f),
        "p_bits": int(p.nbits()),
        "paper_bits": int(params["paper_bits"]),
        "p": str(p),
    }), flush=True)

    internal_bases = public_bases(E1, E2, a, f)
    print("TORSION_BASIS_OK", flush=True)
    secret, h, D_P, D_Q, bases = forward_public_key(
        (E1, E2), internal_bases, a, secret_profile=secret_profile)
    print("PUBLIC_KEY_OK", flush=True)

    attack_started = time.monotonic()

    def mixed_progress(completed, total, transition):
        if completed % 25 == 0 or completed == total:
            elapsed = time.monotonic()-attack_started
            print(
                f"ATTACK {completed}/{total} {transition.label} "
                f"elapsed={elapsed:.1f}s", flush=True)

    source_state = JacobianState(h)
    dual_generators = (
        source_state.from_raw(D_P), source_state.from_raw(D_Q))
    mixed_chain = MixedPPASChain.from_power_kernel(
        source_state, dual_generators, a,
        progress_callback=mixed_progress)
    if mixed_chain.current_state.kind != "Product":
        raise AssertionError("dual chain did not terminate in a product")
    target_curves = mixed_chain.current_state.curves
    samples = {mixed_chain.current_state.zero()}
    evaluated = 0
    while len(samples) < sample_count:
        random_point = source_state.random_point()
        torsion = source_state.scalar(f, random_point)
        assert source_state.is_zero(source_state.scalar(2**a, torsion))
        image = mixed_chain.evaluate(torsion)
        samples.add(image)
        evaluated += 1
    candidates = recover_matrix_candidates_fast(
        (E1, E2), bases, target_curves, samples, 2**a)
    secret_tuple = tuple(int(v) for v in secret.list())
    if secret_tuple not in candidates:
        raise AssertionError("secret matrix missing from recovered list")
    public_matches = []
    verification_failures = []
    if exhaustive:
        public_matches, verification_failures = exhaustive_candidate_filter(
            (E1, E2), bases, a, candidates, (h, D_P, D_Q),
            progress=25 if name != "toy" else 0)
        if secret_tuple not in public_matches:
            raise AssertionError("true secret failed exhaustive public-key check")
        print("EXHAUSTIVE_CANDIDATE_CHECK_OK", flush=True)
    elapsed = time.monotonic() - started
    result = {
        "level": name,
        "a": int(a),
        "p_bits": int(p.nbits()),
        "samples": int(len(samples)),
        "evaluated": int(evaluated),
        "candidate_count": int(len(candidates)),
        "secret_in_list": True,
        "secret_profile": secret_profile,
        "exhaustive": bool(exhaustive),
        "public_match_count": int(len(public_matches)),
        "secret_recovered": bool(secret_tuple in public_matches),
        "recovered_secret_matrix": (
            [str(value) for value in public_matches[0]]
            if len(public_matches) == 1 else None),
        "verification_failures": verification_failures,
        "elapsed_seconds": float(elapsed),
    }
    print(json.dumps(result), flush=True)
    print(f"RECOVERY_LEVEL_{name}_OK", flush=True)


def main_official():
    parser = argparse.ArgumentParser()
    parser.add_argument("--level", choices=PARAMETERS, required=True)
    parser.add_argument("--samples", type=int, default=8)
    parser.add_argument("--exhaustive", action="store_true")
    parser.add_argument(
        "--secret-profile", choices=("simple", "random"), default="simple")
    args = parser.parse_args()
    run_level(
        args.level, args.samples, exhaustive=args.exhaustive,
        secret_profile=args.secret_profile)


if __name__ == "__main__":
    main_official()
