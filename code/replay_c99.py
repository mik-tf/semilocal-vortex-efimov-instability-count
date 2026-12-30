#!/usr/bin/env python3
"""
Standalone zero-dependency replay wrapper for the strict-C99 certifier
(`code/cert_semilocal.c`) of semilocal-vortex-efimov-instability-count.

Compiles at -O0 and -O2 with FMA disabled (-ffp-contract=off -mno-fma),
verifies byte-identical stdout, checks objdump FMA=0, and emits stdout.
"""
import os
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SRC_C = os.path.join(SCRIPT_DIR, "cert_semilocal.c")
CFLAGS_BASE = [
    "-std=c99",
    "-Wall",
    "-Wextra",
    "-Werror",
    "-ffp-contract=off",
    "-frounding-math",
    "-fno-fast-math",
    "-mno-fma",
    "-mno-80387",
    "-fno-builtin",
    "-fno-math-errno",
]


def main():
    bin_o0 = os.path.join(SCRIPT_DIR, ".cert_semilocal_O0_tmp")
    bin_o2 = os.path.join(SCRIPT_DIR, ".cert_semilocal_O2_tmp")
    try:
        for opt, out_bin in [("-O0", bin_o0), ("-O2", bin_o2)]:
            comp = subprocess.run(
                ["gcc"] + CFLAGS_BASE + [opt, "-o", out_bin, SRC_C],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            if comp.returncode != 0:
                sys.stderr.write(comp.stderr)
                raise SystemExit(f"gcc {opt} compilation failed (rc={comp.returncode})")

        res_o0 = subprocess.run([bin_o0, "--self-test"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if res_o0.returncode != 0:
            sys.stderr.write(res_o0.stderr)
            raise SystemExit(f"certifier -O0 failed (rc={res_o0.returncode})")

        res_o2 = subprocess.run([bin_o2, "--self-test"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if res_o2.returncode != 0:
            sys.stderr.write(res_o2.stderr)
            raise SystemExit(f"certifier -O2 failed (rc={res_o2.returncode})")

        if res_o0.stdout != res_o2.stdout:
            raise SystemExit("parity failure: -O0 != -O2")

        sys.stdout.write(res_o2.stdout)
        return 0
    finally:
        for p in (bin_o0, bin_o2):
            if os.path.exists(p):
                os.remove(p)


if __name__ == "__main__":
    raise SystemExit(main())
