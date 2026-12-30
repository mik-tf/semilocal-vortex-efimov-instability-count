# Provenance

Paper: "2D Semilocal Vortex Transverse Spectrum: Bogomolny Threshold Kernel, Stability Dichotomy, and All-Channel Logarithmic Efimov Instability Count", author Michaël Perreault. Dates are local time (UTC-5). Commits are those of the research repository.

## Timeline

| Date | Step | Commit |
|---|---|---|
| 2026-12-29 | Initial R1 submission (`paper.md`, `intro/intro.md`, `lean/SemilocalVortex/`, `code/cert_semilocal.c`, `code/verify_sympy_mpmath.py`, figures, internal literature-check log, and release metadata). | `6e17ee6f8c22` |
| 2026-12-29 | R2 revision addressing R1 referee and writing findings: fixed `2 pi` normalization in Intro Eq. (1.4), Lemma 3.1, and Lemma 3.3; completed Lemma 2.1 cutoff factor (`16`), $k=0$ truncation, normalized Weyl vectors, and finite-$\beta$ bound; corrected `[GS00]` rescaling (`lambda/2` and gauge coeff `1`); clarified conditional Lean hypothesis scope (`OrderedFieldOps` + 49 declarations / 12 exported theorems); fixed `sl_interval.h` MXCSR full save/restore and downward/upward squares in `iv_sqrt`; added fail-closed BVP residual, `bisect_birth` endpoint/mode checks, paired S1-S6 sabotage predicates + real `RC=-inf` fault; added 50-digit hex containment & SciPy DOP853 checks to `verify_sympy_mpmath.py`; updated Figure 2(b) to sufficient $C_2 = 1.65$; removed all prose backticks in `paper.md`. | `012418765127` |
| 2026-12-29 | R3 micro-fixes addressing R2 referee findings: distinguished algebraic `theta_s` quotient from derivative and six supplied inequalities in `efimov_prufer_counting_bound` across `paper.md`, `intro/intro.md`, `PROVENANCE.md`, and the paper manifest; clarified the $k = +n$ ($m = 0$) interior-zero check in `code/cert_semilocal.c` and `paper.md`; added origin local-$L^2$ ($2k+1$) and $k = n-1$ Dirichlet ($2(k-n)-1 = -3$) exponent assertions and scoped PASS message in `code/verify_sympy_mpmath.py`; qualified the heuristic $-n^2/r^2$ / constant-well wording in `intro/intro.md`. | `e1779f2ba1fb` |
| 2026-12-29 | R4 intro precision refinement: explicitly named the two domain-splitting, two annulus Sturm-count, and two phase-error inequalities in `intro/intro.md`. | R4 revision on `wp_semilocal_vortex_efimov_count` |

Working records (literature check and review logs) are kept in the research repository outside any public release file list. The certified program outputs and SHA-256 checksums are in `results/` and `results/SHA256SUMS`.

## Authorship and Cross-Family Verification

- Named author: Michaël Perreault, ORCID 0009-0003-0017-7658.
- Author model family: Gemini (Google).
- Referee model family: ChatGPT (OpenAI) and Qwen (Alibaba).
- Priority auditor model family: ChatGPT (OpenAI).
- AI tools were used under the author's direction, as described in the paper (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Qwen (Alibaba)` and `Grok (xAI)`). None of them is a named author.
- Prior work by others is cited in the paper.

## Unformalized-Prose Lemma Inventory

Lean 4.36.0 (`lean/SemilocalVortex/`, `lake env leanchecker SemilocalVortex` exit 0, 49 declarations including helpers; 11 exported theorems depending on zero axioms and `SemilocalVortex.int_mu_sq_pos` depending only on `[propext, Quot.sound]`) formalizes the algebraic identities and conditional Prüfer counting implication over an abstract ordered field interface `OrderedFieldOps R` (and `Int`) - explicitly assuming the expanded ODE derivatives, gauge identities, `[GS00]` slope signs, the analytic derivative identification of the Prüfer quotient `theta_s := (v_s^2/mu - v v_ss/mu)/rho^2` in `prufer_phase_derivative_identity`, and the six supplied splitting, Sturm annulus, and phase-error inequalities combined by `efimov_prufer_counting_bound` (with no operator domain, Sobolev integration, or spectral theorem formalized in Lean). Specifically, it proves: exterior channel comparison (`channel_comparison_ge_pos`, `channel_comparison_le_neg`), exact $\beta = 1$ Bogomolny operator factorization (`bogomolny_factorization_identity`), log-radius supersolution identity and sign corollaries across $\beta < 1$, $\beta = 1$, and $\beta > 1$ (`log_radius_supersolution_identity`, `bogomolny_kernel_vanishes`, `subcritical_supersolution_pos`, `supercritical_negative_test`), transformed $u = f v$ potential reduction (`transformed_potential_identity`), algebraic Prüfer quotient formula and derivative error bound (`prufer_phase_derivative_identity`, `prufer_phase_error_bound`), conditional combination of the six supplied splitting/Sturm/phase bounds (`efimov_prufer_counting_bound`), and positivity of $\mu^2 = n^2 - k^2$ for $|k| < n$ (`int_mu_sq_pos`).

The analytic functional-analytic bridges and differential estimates reside in `paper.md`, backed by SymPy (`S1` to `S7`), 50-digit `mpmath`, and zero-libm C99 diagnostics:

| Lemma / Result | Status | Kind | Verification & Reviewer Family |
|---|---|---|---|
| Lemma 2.1 (`lem.ess`): Core density, domain inclusion $\mathcal{D}(Q_k) \subset H^1_{\mathrm{loc}}(\mathbb{R}^2)$, and $\sigma_{\mathrm{ess}}(L_k) = [0, \infty)$ | `new` (Friedrichs + Persson/Weyl application) | $C_c^\infty((0,\infty))$ capacity cutoff + exponential potential decay | Analytic proof in `paper.md`; boundary check in `code/verify_sympy_mpmath.py`; audited by ChatGPT (OpenAI) |
| Theorem 1.1 (`thm.bogomolny`): $\beta = 1$ factorization $L_k = D_k^* D_k$, zero modes $\psi_k = r^{k-n}f$ ($L^2$ for $0 \le k \le n-2$, threshold resonance at $k = n-1$) | `new` (analytic + Lean 4 algebraic factorization) | First-order factorization + $r \to 0, \infty$ asymptotics | `SemilocalVortex.bogomolny_factorization_identity`, SymPy `S2`, zero-libm C99; audited by ChatGPT (OpenAI) |
| Theorem 1.2 (`thm.dichotomy`): Log-radius identity, global stability $N_k(\beta) = 0$ ($\beta \le 1$), exterior stability ($|k| \ge n$), and $N_k(\beta) \ge 1$ ($0 \le k < n$, $\beta > 1$) | `new` (analytic + Lean 4 identities + `[GS00]` Prop. 1) | Agmon ground-state identity + logarithmic cutoff + channel monotonicity | `log_radius_supersolution_identity`, `channel_comparison_ge_pos`, `channel_comparison_le_neg`, `subcritical_supersolution_pos`, `supercritical_negative_test`, SymPy `S1`, `S4`, zero-libm C99; audited by ChatGPT (OpenAI) |
| Lemma 3.1 (`lem.form`): Transformed $u = f v$ quadratic form and ODE | `new` (analytic + Lean 4 + SymPy) | Integration by parts + background $f_{ss}$ substitution | `SemilocalVortex.transformed_potential_identity`, SymPy `S3`; audited by ChatGPT (OpenAI) |
| Lemma 3.2 (`lem.core`): Uniform core bounds $f \ge 1/2$ on $[r_1, \infty)$ and $N_k^{(0, r_1)} \le M_{\mathrm{core}}(n)$ | `new` (analytic Riccati slope + disk scaling) | $0 < q \le n$ maximum principle + $J_0$ Dirichlet eigenvalue bound | Analytic proof in `paper.md`, C99 large-$\beta$ checks; audited by ChatGPT (OpenAI) |
| Lemma 3.3 (`lem.gauge`): Modified Bessel $K_1$ gauge barriers and exterior nonnegativity $N_k^{(R,\infty)} = 0$ | `new` (analytic + SymPy `S7` + 50-digit `mpmath`) | Maximum principle against $\alpha r K_1(\alpha r)$ + $I_{\mathrm{gauge}}(0,1)$ | Analytic proof in `paper.md`, SymPy `S6`, `S7`, `mpmath` $I_{\mathrm{gauge}}(0,1)$ and $R_{n,k}$; audited by ChatGPT (OpenAI) |
| Theorem 1.3 (`thm.efimov`): All-channel logarithmic Efimov count $N_k(\beta) = \frac{\sqrt{n^2-k^2}}{2\pi}\ln\beta + O_{n,k}(1)$ for all $|k| < n$ | `new` (analytic + Lean 4 Prüfer core + zero-libm C99) | Glazman 2-point splitting + Sturm-Prüfer phase integration + 6/6 sabotage controls | `prufer_phase_derivative_identity`, `prufer_phase_error_bound`, `efimov_prufer_counting_bound`, `int_mu_sq_pos`, SymPy `S5`, C99 + `mpmath`; audited by ChatGPT (OpenAI) |

## Cross-Family Adversarial Priority Audit

- Priority auditor model family: ChatGPT (OpenAI).
- Audit scope: Independent cross-family inspection of proof bodies and intermediate estimates of the adjacent literature (not merely titles and abstracts).
- Search record: Six-source literature search on 29 December 2026 (archived in the internal literature-check log): arXiv, OpenAlex, Crossref, GitHub, and Hexagon answered; live Zenodo query timed out (timeout carries no negative evidence).
- Inspected proof bodies and intermediate estimates:
  - `[FRV06]` (`arXiv:hep-th/0602175`, Section 7, Eq. (7.1)): inspected the proof bodies and intermediate estimates in Section 7 for the transverse eigenvalue equation around embedded Nielsen-Olesen strings, confirming the authors reported a single negative normalizable mode for $\beta > 1$ without deriving the $\sqrt{n^2-k^2}/(2\pi)\,\ln\beta$ Efimov cascade across $|k| < n$.
  - `[GS00]` (`arXiv:math/9904158`, Section 2.2, Proposition 1, Eqs. (11)-(13)): inspected the proof bodies and intermediate estimates in Proposition 1 proving the single-sign defect inequalities $q - (n - a) > 0$ for $\beta < 1$ and $q - (n - a) < 0$ for $\beta > 1$ (under rescaling $t = \sqrt{2}\,r$, $F(t) = f(r)$, $A(t) = a(r)/n$, $\lambda = \beta$, where `[GS00]` Eqs. (11)-(13) have scalar coefficient $\lambda/2$ and gauge coefficient $1$).
  - `[AV00]` (`arXiv:hep-ph/9904229`), `[GOR92]` (`arXiv:hep-th/9203023`), and `[EE07]` (`arXiv:0704.2218`): inspected proof bodies and intermediate estimates in the zero-mode/moduli sections confirming $\beta = 1$ marginal stability and $n - 1$ normalizable complex zero modes in $0 \le k \le n - 2$ (with logarithmic threshold mode at $k = n - 1$).
  - Metadata and citation records verified via Crossref/OpenAlex for `[Hin92]`, `[VA91]`, `[NO73]`, `[Plo81]`, `[BC89]` and monographs `[Bog76]`, `[JT80]`.
- Verdict: Bounded priority `CLEAR`: prior work established $\beta = 1$ threshold stability, explicit $\beta = 1$ zero modes (`[Hin92, GOR92, AV00, EE07]`), vortex profile monotonicity (`[GS00]`), and single-mode instability assertions (`[FRV06]` Eq. (7.1)), while the explicit log-radius identity (Theorem 1.2(1)), uniform all-$\beta$ exterior dichotomy $|k| \ge n$ (Theorem 1.2(3)), and rigorous three-region all-channel logarithmic Efimov instability count $\frac{\sqrt{n^2 - k^2}}{2\pi}\ln\beta + O_{n,k}(1)$ across every $|k| < n$ including negative $k$ (Theorem 1.3) have no matching prior proof in the inspected literature.
