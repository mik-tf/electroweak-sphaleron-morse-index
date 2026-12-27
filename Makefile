# Electroweak Klinkhamer-Manton Sphaleron Morse Index = 1 (m_H/m_W in [1.4, 1.7])
# Build and verify strict-C99 directed-rounding certifier (-O2 and -O0 parity,
# UBSan, zero-FMA/zero-x87/zero-hwsqrt instruction audit), independent
# python-flint (Arb) + mpmath cross-checks, and Lean 4 formalization.

CC ?= gcc
CFLAGS_COMMON = -std=c99 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math \
                -ffp-contract=off -frounding-math -mno-fma -mno-80387 -fno-builtin
PYTHON ?= python3
SLABS ?= 300
SHELL := /bin/bash

.PHONY: all c99 ubsan disasm parity points sabotage selftest python lean figures pdf verify-sums clean

all: c99 points sabotage selftest disasm parity python lean figures pdf verify-sums

c99: code/sph_cert_O2 code/sph_cert_O0

code/sph_cert_O2: code/sph_cert.c code/sph_interval.h code/sph_blocks.h code/sph_profile.h code/sph_spectral.h
	$(CC) $(CFLAGS_COMMON) -O2 -o $@ code/sph_cert.c

code/sph_cert_O0: code/sph_cert.c code/sph_interval.h code/sph_blocks.h code/sph_profile.h code/sph_spectral.h
	$(CC) $(CFLAGS_COMMON) -O0 -o $@ code/sph_cert.c

code/sph_cert_ubsan: code/sph_cert.c code/sph_interval.h code/sph_blocks.h code/sph_profile.h code/sph_spectral.h
	$(CC) $(CFLAGS_COMMON) -O1 -g -fsanitize=undefined -fno-sanitize-recover=all -o $@ code/sph_cert.c

ubsan: code/sph_cert_ubsan
	./code/sph_cert_ubsan --points > /dev/null
	./code/sph_cert_ubsan --sabotage > /dev/null
	./code/sph_cert_ubsan --slabs 300 0 5 > /dev/null

disasm: code/sph_cert_O2 code/sph_cert_O0
	@set -euo pipefail; \
	FMA_RE=':[[:space:]]+vfn?m(add|sub)'; \
	HWSQRT_RE=':[[:space:]]+v?sqrt[sp][sd]'; \
	X87_RE=':[[:space:]]+f(ld|st|add|mul|sub|div|ild|ist|sqrt|xch)([[:space:]]|[a-z0-9]*[[:space:]]|$$)'; \
	printf '  401000:\tvfmadd213sd %%xmm0,%%xmm1,%%xmm2\n' | grep -qE "$$FMA_RE"; \
	printf '  401004:\tsqrtsd %%xmm0,%%xmm1\n' | grep -qE "$$HWSQRT_RE"; \
	printf '  401008:\tfldl   (%%rax)\n' | grep -qE "$$X87_RE"; \
	{ \
	  echo "=== COMPILER & DISASSEMBLY AUDIT ==="; \
	  $(CC) --version | head -n 1; \
	  echo "CFLAGS=$(CFLAGS_COMMON)"; \
	  for O in 2 0; do \
	    bin="code/sph_cert_O$$O"; \
	    if ! dis="$$(objdump -d --no-show-raw-insn "$$bin")"; then \
	      echo "FAIL: objdump failed on $$bin" >&2; exit 1; \
	    fi; \
	    if ! ldd_out="$$(ldd "$$bin")"; then \
	      echo "FAIL: ldd failed on $$bin" >&2; exit 1; \
	    fi; \
	    fma_rc=0; fma="$$(printf '%s\n' "$$dis" | grep -cE "$$FMA_RE")" || fma_rc=$$?; \
	    if [ "$$fma_rc" -gt 1 ]; then echo "FAIL: grep FMA failed on $$bin (rc=$$fma_rc)" >&2; exit "$$fma_rc"; fi; \
	    hwsqrt_rc=0; hwsqrt="$$(printf '%s\n' "$$dis" | grep -cE "$$HWSQRT_RE")" || hwsqrt_rc=$$?; \
	    if [ "$$hwsqrt_rc" -gt 1 ]; then echo "FAIL: grep hwsqrt failed on $$bin (rc=$$hwsqrt_rc)" >&2; exit "$$hwsqrt_rc"; fi; \
	    x87_rc=0; x87="$$(printf '%s\n' "$$dis" | grep -cE "$$X87_RE")" || x87_rc=$$?; \
	    if [ "$$x87_rc" -gt 1 ]; then echo "FAIL: grep x87 failed on $$bin (rc=$$x87_rc)" >&2; exit "$$x87_rc"; fi; \
	    libm_rc=0; libm="$$(printf '%s\n' "$$ldd_out" | grep -c 'libm')" || libm_rc=$$?; \
	    if [ "$$libm_rc" -gt 1 ]; then echo "FAIL: grep libm failed on $$bin (rc=$$libm_rc)" >&2; exit "$$libm_rc"; fi; \
	    echo "--- $$bin ---"; \
	    echo "FMA=$$fma hwsqrt=$$hwsqrt x87=$$x87 libm=$$libm"; \
	    if [ "$$fma" != "0" ]; then echo "FAIL: $$bin FMA=$$fma" >&2; exit 1; fi; \
	    if [ "$$hwsqrt" != "0" ]; then echo "FAIL: $$bin hwsqrt=$$hwsqrt" >&2; exit 1; fi; \
	    if [ "$$x87" != "0" ]; then echo "FAIL: $$bin x87=$$x87" >&2; exit 1; fi; \
	    if [ "$$libm" != "0" ]; then echo "FAIL: $$bin libm=$$libm" >&2; exit 1; fi; \
	  done; \
	} > results/disasm_audit.txt

points: code/sph_cert_O2
	./code/sph_cert_O2 --points

sabotage: code/sph_cert_O2
	./code/sph_cert_O2 --sabotage

selftest:
	$(PYTHON) code/replay_c99.py --selftest --out build_selftest

slabs: code/sph_cert_O2
	./code/sph_cert_O2 --slabs $(SLABS) 0 $(SLABS)

parity: disasm
	./code/sph_cert_O2 --points > results/points_O2.txt
	./code/sph_cert_O0 --points > results/points_O0.txt
	diff -u results/points_O0.txt results/points_O2.txt
	./code/sph_cert_O2 --sabotage > results/sabotage_O2.txt
	./code/sph_cert_O0 --sabotage > results/sabotage_O0.txt
	diff -u results/sabotage_O0.txt results/sabotage_O2.txt
	./code/sph_cert_O2 --slabs $(SLABS) 0 $(SLABS) > results/slabs$(SLABS)_O2_all.txt
	./code/sph_cert_O0 --slabs $(SLABS) 0 $(SLABS) > results/slabs$(SLABS)_O0_all.txt
	diff -u results/slabs$(SLABS)_O0_all.txt results/slabs$(SLABS)_O2_all.txt
	@set -euo pipefail; \
	h_pts_0="$$(sha256sum < results/points_O0.txt | cut -c1-64)"; \
	h_pts_2="$$(sha256sum < results/points_O2.txt | cut -c1-64)"; \
	h_sab_0="$$(sha256sum < results/sabotage_O0.txt | cut -c1-64)"; \
	h_sab_2="$$(sha256sum < results/sabotage_O2.txt | cut -c1-64)"; \
	h_slb_0="$$(sha256sum < results/slabs$(SLABS)_O0_all.txt | cut -c1-64)"; \
	h_slb_2="$$(sha256sum < results/slabs$(SLABS)_O2_all.txt | cut -c1-64)"; \
	if [ -z "$$h_pts_0" ] || [ "$$h_pts_0" != "$$h_pts_2" ]; then echo "FAIL: points SHA-256 mismatch ($$h_pts_0 vs $$h_pts_2)" >&2; exit 1; fi; \
	if [ -z "$$h_sab_0" ] || [ "$$h_sab_0" != "$$h_sab_2" ]; then echo "FAIL: sabotage SHA-256 mismatch ($$h_sab_0 vs $$h_sab_2)" >&2; exit 1; fi; \
	if [ -z "$$h_slb_0" ] || [ "$$h_slb_0" != "$$h_slb_2" ]; then echo "FAIL: slabs$(SLABS) SHA-256 mismatch ($$h_slb_0 vs $$h_slb_2)" >&2; exit 1; fi; \
	read -r n_bins sum_fma sum_hwsqrt sum_x87 sum_libm <<<"$$(awk '/^FMA=[0-9]+ hwsqrt=[0-9]+ x87=[0-9]+ libm=[0-9]+$$/ { \
	  n++; \
	  for (i = 1; i <= NF; i++) { \
	    split($$i, kv, "="); \
	    if (kv[1] == "FMA") fma += kv[2]; \
	    else if (kv[1] == "hwsqrt") hwsqrt += kv[2]; \
	    else if (kv[1] == "x87") x87 += kv[2]; \
	    else if (kv[1] == "libm") libm += kv[2]; \
	  } \
	} END { printf "%d %d %d %d %d\n", n+0, fma+0, hwsqrt+0, x87+0, libm+0 }' results/disasm_audit.txt)"; \
	if [ "$$n_bins" != "2" ]; then echo "FAIL: expected 2 binary audit records in results/disasm_audit.txt, got $$n_bins" >&2; exit 1; fi; \
	if [ "$$sum_fma" != "0" ]; then echo "FAIL: disasm_audit FMA=$$sum_fma" >&2; exit 1; fi; \
	if [ "$$sum_hwsqrt" != "0" ]; then echo "FAIL: disasm_audit hwsqrt=$$sum_hwsqrt" >&2; exit 1; fi; \
	if [ "$$sum_x87" != "0" ]; then echo "FAIL: disasm_audit x87=$$sum_x87" >&2; exit 1; fi; \
	if [ "$$sum_libm" != "0" ]; then echo "FAIL: disasm_audit libm=$$sum_libm" >&2; exit 1; fi; \
	{ \
	  echo "=== -O0 == -O2 BIT-IDENTICAL PARITY CHECK (RAW %a CERTIFICATES) ==="; \
	  echo "points: PASS (0 bytes diff)"; \
	  echo "sabotage: PASS (0 bytes diff)"; \
	  echo "slabs$(SLABS) ($(SLABS) raw %a slabs + 299 continuations + 3 benchmark attachments): PASS (0 bytes diff)"; \
	  sha256sum results/points_O0.txt results/points_O2.txt results/sabotage_O0.txt results/sabotage_O2.txt results/slabs$(SLABS)_O0_all.txt results/slabs$(SLABS)_O2_all.txt; \
	} > results/parity_check.txt; \
	{ \
	  echo "C99 replay parity summary (full archived record in results/c99_parity_record.txt):"; \
	  echo "FMA=$$sum_fma hwsqrt=$$sum_hwsqrt x87=$$sum_x87 libm=$$sum_libm"; \
	  echo "PARITY_OK: -O0 == -O2 byte-identical, SHA-256 $$h_slb_2"; \
	} > code/c99_parity_record.txt; \
	{ \
	  cat results/disasm_audit.txt; \
	  echo ""; \
	  cat results/parity_check.txt; \
	} > results/c99_parity_record.txt

python:
	$(PYTHON) code/verify_blocks_symbolic.py > results/verify_blocks_symbolic.txt
	$(PYTHON) code/derive_blocks.py > results/derive_blocks.txt
	$(PYTHON) code/verify_zero_modes.py > results/verify_zero_modes.txt
	$(PYTHON) code/verify_arb_mpmath.py > results/verify_arb_mpmath.txt

lean:
	cd lean && set -e && \
	  echo "=== LEAN SOURCE SHA-256 DIGESTS ===" && \
	  sha256sum lean-toolchain lakefile.toml Sphaleron.lean Sphaleron/Algebra.lean Sphaleron/TailBound.lean Sphaleron/GhostSplit.lean Sphaleron/MorseIndex.lean AxiomsCheck.lean && \
	  echo "=== LEAN VERSION ===" && \
	  lake env lean --version && \
	  echo "=== LAKE BUILD ===" && \
	  lake build && \
	  echo "=== LEANCHECKER ===" && \
	  for m in Sphaleron.Algebra Sphaleron.TailBound Sphaleron.GhostSplit Sphaleron.MorseIndex Sphaleron; do \
	    lake env leanchecker $$m || exit 1; \
	    echo "leanchecker $$m: PASS (exit 0)"; \
	  done && \
	  echo "=== AXIOMS CHECK ===" && \
	  lake env lean AxiomsCheck.lean

figures:
	$(PYTHON) figures/make_figures.py

pdf:
	mdtexpdf convert --read-metadata paper.md electroweak-sphaleron-morse-index.pdf
	cd intro && mdtexpdf convert --read-metadata intro.md intro.pdf

verify-sums:
	cd results && sha256sum -c SHA256SUMS

clean:
	rm -f code/sph_cert_O2 code/sph_cert_O0 code/sph_cert_ubsan
