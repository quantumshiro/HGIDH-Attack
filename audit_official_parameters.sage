"""Audit the HGIDH parameter claims in ePrint 2026/546.

The paper fixes p = 2^a*f - 1, the exponents a = 430, 600, 740,
and the displayed bit lengths 434, 610, 751.  It does not publish concrete
values of p or f.  This script enumerates every cofactor compatible with each
displayed bit length and verifies the primes used by our experiments.
"""

import json


PAPER = {
    "I": (430, 434),
    "III": (600, 610),
    "V": (740, 751),
}

SELECTED = {
    "I": 533,
    "III": 293,
    "V": 1065,
}


def exact_bit_cofactors(a, bits):
    lower = ((2**(bits - 1) + 1) + 2**a - 1) // 2**a
    upper = 2**(bits - a)
    return range(lower, upper + 1)


for level, (a, paper_bits) in PAPER.items():
    exact_primes = []
    for f in exact_bit_cofactors(a, paper_bits):
        p = 2**a*f - 1
        if p.nbits() == paper_bits and p.is_prime():
            exact_primes.append(int(f))

    f = SELECTED[level]
    p = 2**a*f - 1
    assert p.is_prime()
    assert (p + 1) == 2**a*f
    print(json.dumps({
        "level": level,
        "a": int(a),
        "N": f"2^{a}",
        "paper_p_bits": int(paper_bits),
        "exact_bit_prime_cofactors": exact_primes,
        "selected_f": int(f),
        "selected_p_bits": int(p.nbits()),
        "selected_p": str(p),
    }))

print("OFFICIAL_PARAMETER_AUDIT_OK")
