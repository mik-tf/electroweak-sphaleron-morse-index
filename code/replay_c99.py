#!/usr/bin/env python3
"""
Standalone zero-dependency replay wrapper for the primary strict-C99 interval
certifier (`code/sph_cert.c`), usable directly inside isolated sandboxes
(`python3 -I ...`) with a writable output directory `{out}`.
"""
import argparse
import os
import re
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SRC_C = os.path.join(SCRIPT_DIR, "sph_cert.c")
CFLAGS = [
    "-std=c99",
    "-pedantic-errors",
    "-Wall",
    "-Wextra",
    "-Werror",
    "-fno-fast-math",
    "-ffp-contract=off",
    "-frounding-math",
    "-mno-fma",
    "-mno-80387",
    "-fno-builtin",
    "-O2",
]
MUTANT_LINE_RE = re.compile(
    r"^\s*\[S(\d+)\]\s+.*?:\s+status=(\S+)\s+g_bad=(\d+)\s+expected=(\S+)\s+ok=(\d+)\s*$"
)


def _run_unsabotaged_control(bin_path):
    """Run the unsabotaged positive control (--points) and assert it passes."""
    ctrl = subprocess.run(
        [bin_path, "--points"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if not (ctrl.returncode == 0 and "PASS" in ctrl.stdout and "FAIL" not in ctrl.stdout):
        raise SystemExit(
            f"unsabotaged positive control failed (rc={ctrl.returncode}):\n"
            f"{ctrl.stdout}\n{ctrl.stderr}"
        )
    return ctrl


def _verify_sabotage_mutants(bin_path, emit_stdout=True):
    """Run negative-control sabotage mutants and assert every mutant fails cleanly."""
    proc = subprocess.run(
        [bin_path, "--sabotage"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if emit_stdout and proc.stdout:
        sys.stdout.write(proc.stdout)
        sys.stdout.flush()
    if proc.stderr:
        sys.stderr.write(proc.stderr)
    if proc.returncode != 0:
        raise SystemExit(f"sabotage suite failed (rc={proc.returncode})")
    if "SABOTAGE SUMMARY: 8 / 8 rejected" not in proc.stdout:
        raise SystemExit("sabotage summary did not confirm 8/8 rejections")
    seen_mutants = []
    for line in proc.stdout.splitlines():
        m = MUTANT_LINE_RE.match(line)
        if not m:
            continue
        idx, status, g_bad, expected, ok_flag = (
            int(m.group(1)),
            m.group(2),
            int(m.group(3)),
            m.group(4),
            int(m.group(5)),
        )
        mutant_rc = 0 if status == "CERT_OK" else 1
        if not (mutant_rc != 0 and status.startswith("CERT_ERR_")):
            raise SystemExit(
                f"sabotaged mutant S{idx} unexpectedly passed: status={status}"
            )
        if not (status == expected and g_bad == 0 and ok_flag == 1):
            raise SystemExit(
                f"sabotaged mutant S{idx} mismatch: status={status} expected={expected} "
                f"g_bad={g_bad} ok={ok_flag}"
            )
        seen_mutants.append(idx)
    if seen_mutants != list(range(1, 9)):
        raise SystemExit(
            f"expected 8 sabotaged mutants S1..S8, got {seen_mutants}"
        )
    return proc.returncode


def main():
    ap = argparse.ArgumentParser(description="Compile and replay code/sph_cert.c")
    ap.add_argument("--mode", choices=("points", "sabotage", "slabs300", "selftest"))
    ap.add_argument("--selftest", action="store_true", help="Run paired positive control and sabotage mutant assertions")
    ap.add_argument("--out", required=True, help="Writable directory for compiled binary")
    args = ap.parse_args()

    mode = "selftest" if args.selftest else args.mode
    if not mode:
        ap.error("one of --mode or --selftest is required")

    os.makedirs(args.out, exist_ok=True)
    bin_path = os.path.join(args.out, f"sph_cert_O2_{mode}")
    compile_cmd = ["gcc"] + CFLAGS + ["-o", bin_path, SRC_C]
    res = subprocess.run(compile_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        sys.stderr.write(res.stderr)
        return res.returncode

    if mode == "points":
        proc = _run_unsabotaged_control(bin_path)
        sys.stdout.write(proc.stdout)
        return proc.returncode
    if mode == "sabotage":
        _run_unsabotaged_control(bin_path)
        return _verify_sabotage_mutants(bin_path, emit_stdout=True)
    if mode == "selftest":
        _run_unsabotaged_control(bin_path)
        rc = _verify_sabotage_mutants(bin_path, emit_stdout=True)
        print("SELFTEST_PASS: unsabotaged positive control passed; 8/8 sabotaged mutants failed as expected")
        return rc
    proc = subprocess.run([bin_path, "--slabs", "300", "0", "300"])
    return proc.returncode


if __name__ == "__main__":
    sys.exit(main())
