# 2D Semilocal Vortex Transverse Spectrum: Bogomolny Threshold Kernel, Stability Dichotomy, and All-Channel Logarithmic Efimov Instability Count

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-29.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25774940.svg)](https://doi.org/10.5281/zenodo.25774940)

Analytic classification of the transverse fluctuation spectrum around degree-$n$ ($n \ge 1$) Nielsen-Olesen vortices in the 2D $SU(2)_{\mathrm{global}} \times U(1)_{\mathrm{local}}$ semilocal model, proving the Bogomolny threshold kernel at $\beta = 1$, global stability for $\beta \le 1$, exterior channel positivity for $|k| \ge n$, and the all-channel logarithmic Efimov instability count $N_k(\beta) = \frac{\sqrt{n^2 - k^2}}{2\pi}\ln\beta + O_{n,k}(1)$ for every $|k| < n$, supported by a standalone zero-sorry Lean 4.36.0 kernel, SymPy/50-digit `mpmath` checks, and a zero-libm C99 diagnostic suite.

## Contents

- `semilocal-vortex-efimov-instability-count.pdf` and `paper.md`: the research paper.
- `intro/`: companion plain-language introduction (`intro.md`, `intro.pdf`, and `intro/figures/`).
- `figures/`: publication figures and `figures/make_figures.py`.
- `code/`: standalone zero-libm C99 diagnostic certifier (`code/sl_interval.h`, `code/cert_semilocal.c`, `code/replay_c99.py`) and SymPy/50-digit `mpmath` verifier (`code/verify_sympy_mpmath.py`).
- `lean/`: standalone zero-sorry Lean 4.36.0 algebraic and Prüfer counting kernel (`lean/`).
- `results/`: verified outputs and `results/SHA256SUMS`.
- `verify.sh`: end-to-end verification script.
- `PROVENANCE.md`: timeline and authorship record.

## Verification

On x86-64 Linux with `gcc`, `objdump`, `readelf`, `ldd`, Python 3 (`sympy`, `mpmath`), and Lean 4.36.0:

```bash
bash verify.sh --fast
bash verify.sh
cd lean && lake build && lake env leanchecker SemilocalVortex && lake env lean AxiomsCheck.lean
```

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
