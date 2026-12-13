# HGIDH Canonical Encoding Profile v1

Status: research-side, non-normative proposal
Date: 2026-12-13

This profile supplies the byte-level details absent from the paper and public
artifact.  It is designed for reproducible cryptanalysis, strict parsing and
known-answer tests.  It is **not** claimed to be compatible with an unpublished
author codec.

## 1. Parameter identifiers

| ID | Level | (a) | (f) | (p=2^a f-1) bits | limb bytes |
|---:|---:|---:|---:|---:|---:|
| `01` | I | 430 | 533 | 440 | 55 |
| `03` | III | 600 | 1248 | 611 | 77 |
| `05` | V | 740 | 1065 | 751 | 94 |

The extension is fixed as

\[
\mathbb F_{p^2}=\mathbb F_p[i]/(i^2+1).
\]

An element \(a+bi\) is encoded as `I2OSP(a,L) || I2OSP(b,L)`, with unsigned
big-endian fixed-width limbs \(L=\lceil\log_2(p)/8\rceil\). Both integers must
be below \(p\); leading zero bytes are mandatory padding, not optional syntax.

## 2. Mumford divisor

A divisor uses one degree byte followed by four fixed \(\mathbb F_{p^2}\)
slots:

```text
deg_u || u0 || u1 || v0 || v1
```

Each field slot occupies `2L` bytes.

| `deg_u` | reconstructed (u) | reconstructed (v) | required zero padding |
|---:|---|---|---|
| 0 | (1) | (0) | all four slots |
| 1 | (x+u_0) | (v_0) | `u1`, `v1` |
| 2 | (x^2+u_1x+u_0) | (v_1x+v_0) | none |

The decoder requires `deg(u)<=2`, monic (u), `deg(v)<deg(u)`, and

\[
v^2\equiv h\pmod u.
\]

The divisor size is `1+8L` bytes.

## 3. Public key

```text
"HGPK" || version=01 || parameter_id || flags=00 || degree_h
|| h0 || h1 || ... || h6
|| D_P || D_Q
```

The seven curve coefficients are always present in ascending degree order.
`degree_h` is 5 or 6; coefficients above that degree must be zero and the
leading coefficient must be nonzero.  The decoder checks squarefreeness,
Mumford validity, nonidentity generators and `D_P != D_Q`.

The separate semantic validator checks exact order \(N\). For a 2-power
subgroup, independence is checked by verifying that
\([N/2]D_P\) and \([N/2]D_Q\) are distinct nonzero 2-torsion points.

The fixed public-key size is

\[
8+7(2L)+2(1+8L)=10+30L.
\]

| Level | one public key | two public keys | four-scalar secret key |
|---|---:|---:|---:|
| I | 1660 bytes | 3320 bytes | 215 bytes |
| III | 2320 bytes | 4640 bytes | 300 bytes |
| V | 2830 bytes | 5660 bytes | 370 bytes |

These are profile-v1 sizes, not confirmation of the smaller byte counts in the
paper's benchmark table.

## 4. Shared-divisor KDF input

```text
"HGSS" || version=01 || parameter_id || flags=00 || reserved=00
|| canonical_Mumford_divisor
```

The input size is `9+8L`: 449, 625 and 761 bytes at Levels I, III and V.

Profile-v1 derives the key as follows:

1. `state = H(encoded_shared_input)`;
2. repeat 1000 times: `state = H(state)`;
3. output the first (lambda/8) bytes.

Here `H=SHA-256` at Level I and `H=SHA-512` at Levels III/V.  The magic,
version and parameter ID provide domain and parameter separation.  No Python
or Sage string representation is hashed.

## 5. Strict rejection rules

The decoder rejects:

- wrong magic, version, parameter ID, flags or reserved byte;
- truncation, trailing bytes, and any non-fixed length;
- field limbs at least (p);
- invalid degree tags, nonzero padding or nonzero coefficients above `degree_h`;
- zero leading coefficient or singular curve polynomial;
- noncanonical identity, invalid Mumford congruence or public identity point;
- duplicate public generators.

`test_hgidh_wire.sage` exercises 55 malformed inputs covering these classes.
The exact-order and mod-2 independence check is tested separately on an
explicit genus-2 2-torsion basis.

## 6. Known-answer tests

`hgidh_wire_kat.json` contains complete public-key bytes, KDF-input bytes and
derived keys for all three levels.  The fixture is

\[
h=x^5+2x+1,\quad D_P=(x,1),\quad D_Q=(x-1,2),
\quad D_S=(x^2-x,x+1).
\]

The Sage implementation generates and parses the vectors.  The independent
standard-library checker `check_hgidh_wire_kat.py` reconstructs every byte from
integer arithmetic and checks the full vectors, sizes, SHA-256 fingerprints and
derived keys without importing Sage or `hgidh_wire.py`.

## 7. Claim boundary

This profile permits exact size claims, strict decoder tests and independent
KAT reproduction for itself.  It does not establish bit-for-bit compatibility
with the authors because no author wire codec or byte test vector is public.
The encoding-independent dual-kernel attack and the public-artifact fallback
attack remain valid independently of this proposal.
