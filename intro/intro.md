---
title: "An Infinite Cascade Inside a Magnetic Vortex: Transverse Efimov Instabilities of Semilocal Strings"
author: "Michaël Perreault"
description: "A plain-English companion explaining how embedded Nielsen-Olesen vortices in two-dimensional semilocal theory develop a logarithmic Efimov cascade of transverse instabilities across all angular channels |k| < n, correcting a prior single-mode assertion."
date: "2026-12-29"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Transverse Efimov instabilities of semilocal vortices"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** A magnetic flux tube in a superconductor can acquire a second Higgs field component when its internal symmetry is enlarged to the planar semilocal model, parameterized by a single coupling ratio $\beta > 0$ and integer winding $n \ge 1$. Below the self-dual threshold $\beta = 1$, the vortex resists sideways Higgs condensation completely. Above $\beta = 1$, however, the shrinking scalar core opens an attractive $-n^2/r^2$ inverse-square well between the core radius $1/\sqrt{\beta}$ and the magnetic radius $1$. Instead of a single unstable mode, every angular momentum channel $k$ with $|k| < n$ (including negative $k$) accumulates infinitely many radial instabilities at the logarithmic Efimov rate $\frac{\sqrt{n^2 - k^2}}{2\pi}\ln\beta$ as $\beta \to \infty$. It accompanies the research paper *2D Semilocal Vortex Transverse Spectrum: Bogomolny Threshold Kernel, Stability Dichotomy, and All-Channel Logarithmic Efimov Instability Count*.

**Keywords.** Semilocal vortex, Nielsen-Olesen vortex, Efimov instability, Bogomolny threshold, Morse index, Lean 4.

*Version 1.0.1, 2026-12-29. DOI: [10.5281/zenodo.25774940](https://doi.org/10.5281/zenodo.25774940). Companion introduction. This work is licensed under CC BY 4.0.*

# When a vortex invites a second Higgs field {#sec.intro}

In the standard planar Abelian-Higgs model of Nielsen and Olesen [NO73], a single complex scalar field $\phi_1$ winds $n \ge 1$ times around the vortex core while a magnetic gauge potential $a(r)$ screens the flux at distance $r \sim 1$. The semilocal extension [VA91, AV00] adds a second identical complex scalar field $\phi_2$ with no extra gauge field. Setting $\phi_2 = 0$ leaves the original Nielsen-Olesen vortex intact as an embedded solution, raising a fundamental stability question: when does small transverse condensation into $\phi_2$ lower the energy?

At the exact self-dual coupling $\beta = 1$ [Bog76], Hindmarsh [Hin92] and Gibbons, Ortiz, Ruiz Ruiz, and Samols [GOR92] established marginal stability. Because the second scalar field shares the vacuum $|\phi_1|^2 + |\phi_2|^2 = 1$ with the first, perturbations in $\phi_2$ face zero mass gap at infinity, so the continuous spectrum starts right at $\omega^2 = 0$. What happens at $\beta = 1$ and for arbitrary $\beta > 0$ across every angular harmonic $\phi_2 = e^{i k \theta} u_k(r)$ turns out to obey a remarkably clean exact structure.

# The Bogomolny kernel and why $\beta \le 1$ is safe {#sec.kernel}

At $\beta = 1$, the transverse radial operator $L_k$ factors into a first-order product $D_k^* D_k$, forcing every eigenvalue to be nonnegative. Solving $D_k u = 0$ produces the exact explicit formula $\psi_k(r) = r^{k - n} f(r)$, where $f(r)$ is the vortex amplitude. Checking regularity at $r = 0$ and decay at $r = \infty$ immediately separates all integers $k$: for $0 \le k \le n - 2$, $\psi_k$ is a true square-integrable zero mode (accounting for the familiar $n - 1$ complex size and orientation moduli [EE07]); at $k = n - 1$, $\psi_{n-1}(r) = r^{-1} f(r)$ sits right on the edge of normalizability as a threshold resonance; and all other channels have no square-integrable zero mode.

Away from $\beta = 1$, substituting the same trial function $r^{k-n} f(r)$ into $L_k$ yields a surprisingly simple exact identity in logarithmic radius $s = \ln r$: the sign of $L_k(r^{k-n} f)$ is locked to the sign of $(n - k)[q(r) - (n - a(r))]$, where $q(r) = r f'(r)/f(r)$. By the vortex slope inequality proved by Gustafson and Sigal [GS00], $q - (n - a)$ is strictly positive for $\beta < 1$ and strictly negative for $\beta > 1$. That single sign flip simultaneously proves global stability ($N_k(\beta) = 0$ for every $k \in \mathbb{Z}$) whenever $\beta \le 1$, and guarantees at least one instability in every channel $0 \le k < n$ whenever $\beta > 1$. Meanwhile, comparing $(k - a)^2$ against $(n - a)^2$ rules out instabilities for all exterior channels $|k| \ge n$ at every $\beta > 0$.

# Why an Efimov cascade appears above $\beta = 1$ {#sec.efimov}

What happens inside $|k| < n$ when $\beta$ grows large? As $\beta \to \infty$, the Higgs core shrinks to radius $r_{\mathrm{core}} \sim 1/\sqrt{\beta}$, while the magnetic potential $a(r)$ remains near $0$ until $r \sim 1$. Across the intermediate annulus $1/\sqrt{\beta} \ll r \ll 1$, the vortex profile enters a Gross-Pitaevskii regime where $\beta(f(r)^2 - 1)$ acts heuristically as an attractive $-n^2 / r^2$ inverse-square well.

![Heuristic opening of the inverse-square Efimov well and the degree-2 instability cascade. Panel (a) shows the effective log-radius potential $r^2 V_0(r)$ for $n = 1$, $k = 0$ deepening toward a $-1$ reference level as $\beta$ increases from $1$ to $10^4$. Panel (b) plots the unstable radial mode count $N_k(\beta)$ for $n = 2$, showing logarithmic growth across all three active channels $k \in \{-1, 0, +1\}$ (including the negative channel $k = -1$ whose first birth occurs near $\beta_c \approx 39.50$) while $|k| \ge 2$ remains zero.](figures/fig1_semilocal_efimov_overview.pdf)

<!-- audio-description
Two-panel overview figure. Panel (a) plots effective log-radius potential r^2 V_0(r) against s = ln(r) for n=1, k=0 at beta=1 (shallow dip to -0.39), beta=100 (dip to -1.31), and beta=10^4 (deepening down to -1.46 and broadening across negative s near the -1 dotted reference). Panel (b) plots unstable radial modes N_k(beta) on a log scale of beta for n=2: k=0 climbs 1->2->3, k=+1 climbs 1->2->3, k=-1 starts at 0 and jumps 0->1->2 near beta=39.50 and beta=3700, while |k| >= 2 stays flat at 0.
-->

In logarithmic radius $s = \ln r$, the exact transformed equation retains the damping term $2 q v_s$ and varying coefficient $\mu^2 - 2(n - k) a(e^s)$, behaving heuristically like a constant-depth potential well of depth $\mu^2 = n^2 - k^2 > 0$ over an interval of length $\frac{1}{2}\ln\beta + O(1)$ with bounded integrated Prüfer phase error. Much as a three-body Efimov attraction accumulates bound states inside a critical $1/r^2$ well, increasing $\beta$ by each factor $\exp(2\pi/\sqrt{n^2 - k^2})$ raises the asymptotic count by one radial oscillation on average as $\beta \to \infty$ (without claiming exact finite-$\beta$ period spacing or monotone individual crossings). Counting oscillations via a three-region Sturm-Bessel-Prüfer proof shows that every channel with $|k| < n$, including negative angular momenta $k \in \{-(n-1), \dots, -1\}$, accumulates $N_k(\beta) = \frac{\sqrt{n^2 - k^2}}{2\pi}\ln\beta + O_{n,k}(1)$ negative modes as $\beta \to \infty$.

Figure 1 visualizes both this deepening well and the resulting staircase in $n = 2$, where even the $k = -1$ channel (initially stable at $\beta = 1$) crosses zero at $\beta_c^{(2,-1)} \approx 39.5018$ and then climbs at the same asymptotic rate as $k = +1$. This finding directly corrects Section 7 (Eq. (7.1)) of Forgács, Reuillon, and Volkov [FRV06], who reported a single negative eigenvalue for $\beta > 1$ in the transverse equation; at large $\beta$, a degree-1 vortex already acquires a second unstable $k = 0$ mode at $\beta_2^{(1,0)} \approx 2981.6935$, and higher windings $n \ge 2$ cascade across all $2n - 1$ channels $|k| < n$.

# How the results were verified {#sec.verify}

All three main theorems are proved analytically in the accompanying research paper. To check the algebraic reductions and finite-$\beta$ diagnostics, we combined three layers: a standalone zero-sorry Lean 4.36.0 development certifying the Bogomolny factorization, log-radius supersolution identity, exterior channel comparison, and algebraic/counting core of the Prüfer argument (Lean handles the algebraic Prüfer quotient $\theta_s$, while the main paper provides the analytic profile equations, the Gustafson-Sigal slope signs, the identification of $\theta_s$ with $d\theta/ds$, and the six inequalities supplied to efimov_prufer_counting_bound: two each for domain splitting, the Sturm count on the annulus, and the phase error); symbolic SymPy and working-precision 50-digit mpmath checks; and a zero-libm directed-rounding C99 solver producing byte-identical outputs across GCC 13.3.0, GCC 15.2.0, and Clang 21.1.8 (including UBSan+ASan and six negative-control sabotage tests).

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Stephen Gustafson and Israel Michael Sigal for their foundational stability analysis of magnetic vortices in [GS00], and to Peter Forgács, Sébastien Reuillon, and Mikhail S. Volkov for the transverse semilocal string analysis in [FRV06].

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Qwen (Alibaba) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The full proofs, Lean 4 kernel specification, and numerical diagnostic tables are given in the accompanying research paper *2D Semilocal Vortex Transverse Spectrum: Bogomolny Threshold Kernel, Stability Dichotomy, and All-Channel Logarithmic Efimov Instability Count*.

# References {#sec.references .unnumbered}

**[AV00]** A. Achúcarro and T. Vachaspati, *Semilocal and electroweak strings*, Phys. Rept. **327** (2000), 347-426, arXiv:hep-ph/9904229.

**[Bog76]** E. B. Bogomolny, *Stability of classical solutions*, Sov. J. Nucl. Phys. **24** (1976), 449-454.

**[EE07]** M. Eto, J. Evslin, K. Konishi, G. Marmorini, M. Nitta, K. Ohashi, W. Vinci, and N. Yokoi, *On the moduli space of semilocal strings and lumps*, Phys. Rev. D **76** (2007), 105002, arXiv:0704.2218, doi:10.1103/PhysRevD.76.105002.

**[FRV06]** P. Forgács, S. Reuillon, and M. S. Volkov, *Twisted Superconducting Semilocal Strings*, Nucl. Phys. B **751** (2006), 390-418, arXiv:hep-th/0602175, doi:10.1016/j.nuclphysb.2006.06.016.

**[GOR92]** G. W. Gibbons, M. E. Ortiz, F. Ruiz Ruiz, and T. M. Samols, *Semilocal strings and monopoles*, Nucl. Phys. B **385** (1992), 127-144, arXiv:hep-th/9203023, doi:10.1016/0550-3213(92)90097-U.

**[GS00]** S. Gustafson and I. M. Sigal, *The Stability of Magnetic Vortices*, Commun. Math. Phys. **212** (2000), 257-275, arXiv:math/9904158.

**[Hin92]** M. Hindmarsh, *Existence and stability of semilocal strings*, Phys. Rev. Lett. **68** (1992), 1263-1266, doi:10.1103/PhysRevLett.68.1263.

**[NO73]** H. B. Nielsen and P. Olesen, *Vortex-line models for dual strings*, Nucl. Phys. B **61** (1973), 45-61, doi:10.1016/0550-3213(73)90350-7.

**[VA91]** T. Vachaspati and A. Achúcarro, *Semilocal cosmic strings*, Phys. Rev. D **44** (1991), 3067-3071, doi:10.1103/PhysRevD.44.3067.
