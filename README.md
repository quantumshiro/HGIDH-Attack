# HGIDH adjoint-kernel key-recovery artifact

This repository contains the implementation and verification artifacts for a
adjoint-kernel key-recovery attack on Hyperelliptic Gluing Isogeny
Diffie--Hellman (HGIDH).  Given a validated public key, the implementation
constructs the exposed adjoint kernel, evaluates the resulting isogeny chain,
recovers a constant-size list of secret matrices, and regenerates the public
key to select matching candidates.

The Japanese manuscript and its compiled PDF are included in `paper/`.

## Contents

- `hgidh_official_scale.sage`: Level I, III, and V list and unique-key recovery.
- `mixed_ppas_chain.sage`: Jacobian/product chain-state branching.
- `theta_level4_fallback.sage`: the marked level-4 local `(2,2)` quotient,
  including coordinate alignment for arbitrary kernels, even-degree good lifts, point
  evaluation, and post-quotient `A[8]` regeneration.
- `jacobian_product_involution.sage`, `product_local_quotient.sage`, and
  `odd_degree_normalization.sage`: local quotient and normalization routines.
- `uniform_mumford_sampler.sage`: uniform Jacobian torsion sampling.
- `DualKernelRecovery.lean` and `hgidh_key_recovery.cv`: formal models of the
  algebraic implications and the session-key reduction.
- `hgidh_wire.py`, `hgidh_wire_kat.json`, and their tests: comparison encoding,
  known-answer tests, and malformed-input rejection.
- `prepare_author_reference.sh` and the `author_*`/`recover_author_*` scripts:
  reproducible audit of the public HGIDH artifact.
- [`paper/hgidh_dual_kernel_attack_ja.pdf`](paper/hgidh_dual_kernel_attack_ja.pdf):
  the Japanese manuscript; its LaTeX sources and bibliography are in the same
  directory.

Third-party isogeny implementations are pinned as Git submodules.  Clone with

```sh
git clone --recurse-submodules https://github.com/quantumshiro/HGIDH-Attack.git
```

The level-4 fallback uses the `sage` branch of AVIsogenies at the commit
recorded by the submodule.  It does not install the package globally; the
verification scripts import it directly from `vendor/avisogenies-sage`.
`prepare_avisogenies.sh` applies the four compatibility fixes recorded in
`patches/avisogenies-sage.patch`; `verify.sh` invokes it automatically.

## Requirements

- SageMath 10.7
- Python 3
- ripgrep
- Lean 4.33.0
- CryptoVerif 2.13
- LuaLaTeX, `latexmk`, and Biber (to rebuild the manuscript)

Set `CRYPTOVERIF_BIN` to the CryptoVerif executable unless it is available as
`cryptoverif` on `PATH`.  A local `vendor/CryptoVerif/cryptoverif` executable is
also detected.

## Verification

The regression suite is

```sh
sh verify.sh
```

The three full-size list-recovery experiments are

```sh
sh verify_official.sh
```

The three full-size unique-key recovery experiments are

```sh
sh verify_key_recovery.sh
```

The latter two suites are substantially slower than the regression suite.
Machine-readable reference results are included as JSON files.

## Manuscript

Build the Japanese manuscript with

```sh
make -C paper
```

The tracked PDF is the release build.  LaTeX intermediate files and local
proofreading data are excluded from the repository.

## Public-artifact audit

The audited HGIDH distribution is the `HOGIDH_SageMath.zip` archive at commit
`e3c2c53` of
[`College-of-Computing/Gluing_ODH`](https://github.com/College-of-Computing/Gluing_ODH).
This optional audit requires `unzip`,
[`uv`](https://docs.astral.sh/uv/), and `pycrefine`.  To obtain and decompile
the public bytecode into a temporary directory, run

```sh
sh prepare_author_reference.sh /tmp/hgidh-author-reference
```

The resulting source path may be supplied through `HGIDH_AUTHOR_SOURCE` when
running `verify.sh`.

## Encoding scope

`HGIDH_CANONICAL_ENCODING.md` specifies a comparison profile used for byte
counts, KATs, and decoder rejection tests.  It is not a wire format specified
by the original HGIDH proposal.
