# Certified Morse Index One of the Three-Dimensional SU(2)-Higgs Sphaleron for Mass Ratios in [1.4, 1.7]

Michaël Perreault, ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-27. (DOI: [10.5281/zenodo.25677694](https://doi.org/10.5281/zenodo.25677694))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25677694.svg)](https://doi.org/10.5281/zenodo.25677694)

We prove that in static three-dimensional SU(2)-Higgs theory at zero Weinberg mixing angle, for every real Higgs-to-W mass ratio `rho = m_H / m_W` in `[1.4, 1.7]` (containing the physical electroweak ratio near `1.55781`), a smooth Klinkhamer-Manton hedgehog sphaleron `(A, phi)` exists on `[0, infinity)`, continues uniquely across 300 exact rational slabs inside archived eight-dimensional shooting boxes, is a critical point of the full energy on the affine space `(A, phi) + H^1`, and has exact physical Morse index 1 and exact physical kernel dimension 6 modulo infinitesimal gauge transformations.

## Main results

- **Profile existence, local uniqueness, and continuous branch continuation.** On each of 300 exact rational slabs covering `[1.4, 1.7]` with zero gaps, a standalone directed-rounding C99 certifier proves existence and local uniqueness within archived eight-dimensional shooting boxes `X[0..7]`, glues all 299 shared rational junctions by certified common-endpoint boxes `X_pt subset X_{s-1} cap X_s`, and verifies `-1 < w(r) < 1` and `h(r) > 0` for all `r > 0` (with `h(r) < 1` following from the Higgs ODE interior-maximum argument).
- **Exact physical Morse index 1.** Modulo infinitesimal gauge transformations `T(H^2(R^3, su(2)))`, the second variation `Q` has a unique simple negative eigenvalue `mu_0(rho)` in the grand-spin `K = 0` even-parity three-component sector, satisfying `mu_0(rho) in [-2.80, -0.6367] m_W^2` uniformly across `[1.4, 1.7]`, with tighter certified exact dyadic two-sided brackets at `rho in {1.4, 1.558, 1.7}` attached to the continued branch by full eight-coordinate box containment.
- **Exact physical kernel dimension 6.** The physical kernel is spanned by the three translation modes (`K = 1` odd, 5-component block) and the three custodial isorotation modes (`K = 1` even, 6-component block). Every remaining sector (`K = 0` odd and all `K >= 2`) is strictly positive at zero.

Nonzero Weinberg mixing angle, higher mass ratios approaching the Yaffe-Kunz-Brihaye bisphaleron bifurcations, and global uniqueness over all of configuration space lie outside the scope of the research paper.

## Contents

| Path | What it is |
|:--|:--|
| `paper.md`, `electroweak-sphaleron-morse-index.pdf` | the research paper |
| `intro/intro.md`, `intro/intro.pdf` | a plain-language introduction for non-specialists |
| `code/` | standalone zero-`libm` strict-C99 interval certifier (with GCC x86-64 MXCSR extensions), exact SymPy block verifier, and independent Python/Arb cross-checks |
| `lean/` | Lean 4 project on Lean v4.36.0 (`Algebra`, `TailBound`, `GhostSplit`, `MorseIndex`, `Sphaleron`) |
| `figures/` | three Okabe-Ito publication figures (PDF and PNG) and `make_figures.py` |
| `results/` | archived `%a` certificates, `-O0`/`-O2` parity, UBSan, disassembly, SymPy symbolic, Python/Arb, Lean logs, and `SHA256SUMS` |
| `PROVENANCE.md` | commit log, authorship, and unformalized-prose lemma inventory |

## Verification

```text
make c99 ubsan parity   # strict C99, UBSan, full -O0 == -O2 300-slab parity
make python             # SymPy symbolic, C-source block, zero-mode, and Arb/mpmath checks
make lean               # Lean 4 build, fail-fast leanchecker, axioms check
make figures            # regenerate PDF and PNG figures from archived results
make verify-sums        # verify SHA-256 checksums in results/SHA256SUMS
```

The C99 certifier compiles with zero diagnostics under `gcc -std=c99 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -mno-80387 -fno-builtin` (using GCC x86-64 `__asm__ volatile` MXCSR rounding extensions), emits zero FMA, hardware-sqrt, or x87 instructions, passes UndefinedBehaviorSanitizer cleanly, produces bit-identical `-O0` and `-O2` certificates across all 300 slabs, and rejects 8/8 falsified sabotage tests. `code/verify_blocks_symbolic.py` verifies Eq. (9) and all 140 C-source block matrix identities symbolically with zero residual, as well as orthogonality and `C_K(1)` diagonalization of the five normalized `Q_{K,+-}` matrices from `code/sph_blocks.h` and their rescaling by independently supplied squared norms `d_i` (without reading `lean/Sphaleron/Algebra.lean` or testing `Z[sqrt(2), sqrt(3)]` ring membership). The Lean 4 project builds with zero `sorry`, zero `native_decide`, and standard axioms only, checking separate algebraic identities (including unnormalized `L`-eigenbasis orthogonalization over `Z[sqrt(2), sqrt(3)]`), integer-to-ordered-ring `K >= 5` tail arithmetic, abstract ghost-splitting and codimension-1 index lemmas, and a conditional sector-summation root theorem taking abstract per-sector count inequalities and zero-mode lower bounds as fields of `CertifiedSphaleronWitness` (with no `rho`, fields, or C99 outputs inside Lean).

## Cite as

Michaël Perreault, *Certified Morse Index One of the Three-Dimensional SU(2)-Higgs Sphaleron for Mass Ratios in [1.4, 1.7]*, research paper, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The manuscripts, archived certificates, and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The C99 code, Python scripts, and Lean 4 formalization are licensed under the MIT License (`LICENSE`).
