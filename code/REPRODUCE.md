# Reproduction Guide

All commands below are intended to be run from the repository root directory.

1. **Strict ISO C99 certifier, disassembly audit, UBSan, and `-O0 == -O2` SHA-256 parity:**
   `make c99 ubsan parity`
   Compiles `code/sph_cert.c` at `-O2`, `-O0`, and `-O1 -fsanitize=undefined -fno-sanitize-recover=all` with `-std=c99 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -mno-80387 -fno-builtin`, runs `objdump -d --no-show-raw-insn` and `ldd` audits (`FMA=0 hwsqrt=0 x87=0 libm=0`), verifies byte-identical `-O0 == -O2` SHA-256 parity across `--points`, `--sabotage`, and `--slabs 300 0 300`, and records the results in `results/disasm_audit.txt`, `results/parity_check.txt`, `results/c99_parity_record.txt`, and `code/c99_parity_record.txt`.
2. **Paired positive control and negative-control sabotage suite (`8/8` rejections):**
   `python3 code/replay_c99.py --selftest --out build_selftest`
   (or `make selftest`). Asserts that the unsabotaged `--points` positive control passes (`rc == 0`) and that all 8 deliberately falsified sabotage claims (`S1` through `S8`) reject with their exact expected `CERT_ERR_*` status codes (`mutant_rc != 0`) and `g_bad = 0`.
3. **Symbolic SymPy, helicity block, zero-mode, and Arb/mpmath cross-checks:**
   `make python`
   Runs `code/verify_blocks_symbolic.py`, `code/derive_blocks.py`, `code/verify_zero_modes.py`, and `code/verify_arb_mpmath.py`.
4. **Lean 4.36.0 algebraic formalization:**
   `make lean`
   Builds `lean/` with `lake build`, runs fail-fast `lake env leanchecker` on all five modules, and checks `AxiomsCheck.lean` (0 `sorry`, 0 `native_decide`, standard axioms only).
5. **Figures, PDFs, and SHA-256 checksums:**
   `make figures pdf verify-sums`
