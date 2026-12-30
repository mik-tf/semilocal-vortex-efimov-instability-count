---
title: "2D Semilocal Vortex Transverse Spectrum: Bogomolny Threshold Kernel, Stability Dichotomy, and All-Channel Logarithmic Efimov Instability Count"
description: "An analytic and formally supported classification of the transverse fluctuation spectrum around degree-n Nielsen-Olesen vortices in the 2D semilocal model, proving the Bogomolny threshold kernel at beta = 1, global stability for beta <= 1, exterior channel positivity for |k| >= n, and the logarithmic Efimov instability count N_k(beta) = sqrt(n^2 - k^2) ln(beta)/(2 pi) + O(1) across all |k| < n."
author: "Michaël Perreault"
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
header_title: "2D Semilocal Vortex Transverse Spectrum"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We classify the linearized transverse fluctuation spectrum around the positive monotone degree-$n$ ($n \ge 1$) Nielsen-Olesen vortex in the planar $SU(2)_{\mathrm{global}} \times U(1)_{\mathrm{local}}$ semilocal model for every coupling $\beta > 0$ and angular channel $k \in \mathbb{Z}$. For $L_k = -\partial_r^2 - \frac{1}{r}\partial_r + \frac{(k - a)^2}{r^2} + \beta(f^2 - 1)$ on $L^2((0,\infty), r\,dr)$, $\sigma_{\mathrm{ess}}(L_k) = [0, \infty)$ and three theorems govern the radial negative Morse index $N_k(\beta)$ (real field index $2 N_k(\beta)$). First, at $\beta = 1$, $L_k = D_k^* D_k$ with $D_k = \partial_r - (k-a)/r$ yields zero modes $\psi_k = r^{k-n} f$ for $0 \le k \le n - 1$ ($L^2$ for $0 \le k \le n - 2$, threshold resonance at $k = n - 1$). Second, the log-radius identity $r^2 L_k(r^{k-n} f)/(r^{k-n} f) = -2(k-n)[q - (n-a)]$ ($q = r f'/f$) and $q - (n-a) > 0$ ($\beta < 1$) imply $N_k(\beta) = 0$ for all $\beta \le 1$, $k \in \mathbb{Z}$; for $\beta > 1$, $N_k(\beta) = 0$ for $|k| \ge n$ and $N_k(\beta) \ge 1$ for $0 \le k < n$. Third, as $\beta \to \infty$, a three-region Sturm-Bessel-Prüfer analysis proves $N_k(\beta) = \sqrt{n^2 - k^2}/(2\pi)\,\ln\beta + O_{n,k}(1)$ for every $|k| < n$ (including $k < 0$), correcting Section 7 (Eq. (7.1)) of Forgács, Reuillon, and Volkov (arXiv:hep-th/0602175). Algebraic factorizations, log-radius identities, channel comparisons, and the Prüfer counting core are formalized in Lean 4.36.0 (zero sorry, conditional on text analytic bridges), alongside SymPy, 50-digit mpmath, and a zero-libm C99 diagnostic suite computing birth thresholds ($\beta_2^{(1,0)} \approx 2981.6934$, $\beta_c^{(2,-1)} \approx 39.501777$) and outward-rounded remainders across $n = 1, 2, 3$ and $\beta \in [10, 50000]$.

**Keywords.** Semilocal vortex, Nielsen-Olesen vortex, Bogomolny threshold, Efimov instability, Morse index, Prüfer phase, Sturm-Liouville theory, Lean 4.

**MSC 2020.** 35Q51, 35P05, 81T13, 34B24.

*Version 1.0.1, 2026-12-29. DOI: [10.5281/zenodo.25774940](https://doi.org/10.5281/zenodo.25774940). Research paper. This work is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

In the two-dimensional $SU(2)_{\mathrm{global}} \times U(1)_{\mathrm{local}}$ semilocal field theory introduced by Vachaspati and Achúcarro [VA91] (reviewed in [AV00]), the static energy functional for a complex Higgs doublet $\Phi = (\phi_1, \phi_2) \in \mathbb{C}^2$ coupled to an Abelian gauge potential $A = (A_1, A_2)$ on $\mathbb{R}^2$ is
$$E(\phi_1, \phi_2, A) = \int_{\mathbb{R}^2} \left[ \frac{1}{2} F_{12}^2 + |D_A \phi_1|^2 + |D_A \phi_2|^2 + \frac{\beta}{2}\left(|\phi_1|^2 + |\phi_2|^2 - 1\right)^2 \right] d^2 x, \tag{1.1}$$
where $F_{12} = \partial_1 A_2 - \partial_2 A_1$, $D_A = \nabla - i A$, and $\beta > 0$ is the dimensionless ratio of scalar to gauge squared masses ($\beta = m_H^2 / m_A^2$). Every Nielsen-Olesen vortex [NO73] of the single-component Abelian-Higgs model embeds into (1.1) as the radially symmetric configuration of topological winding $n \ge 1$,
$$\phi_1(r, \theta) = f(r) e^{i n \theta}, \qquad \phi_2(r, \theta) = 0, \qquad A(r, \theta) = \frac{a(r)}{r} \hat{e}_\theta, \tag{1.2}$$
where the positive monotone radial profiles $(f, a)$ solve the Euler-Lagrange boundary-value system
$$f'' + \frac{1}{r} f' - \frac{(n - a)^2}{r^2} f + \beta (1 - f^2) f = 0, \qquad a'' - \frac{1}{r} a' + 2(n - a) f^2 = 0, \tag{1.3}$$
subject to $f(0) = 0$, $a(0) = 0$, $f(\infty) = 1$, and $a(\infty) = n$. Existence and strict monotonicity ($0 < f(r) < 1$, $f'(r) > 0$, $0 < a(r) < n$, $a'(r) > 0$ for all $r > 0$) for every $n \ge 1$ and $\beta > 0$ follow from Plohr [Plo81], Berger and Chen [BC89], and Gustafson and Sigal [GS00] (in [GS00, Eqs. (11)-(13)], where the scalar coupling coefficient is $\lambda/2$ and the gauge coefficient is $1$, rescaling $t = \sqrt{2}\,r$ and setting $f(r) = F(t)$, $a(r) = n A(t)$, and $\lambda = \beta$ reduces the profile equations identically to (1.3)). At the Bogomolny self-dual coupling $\beta = 1$ [Bog76, JT80], (1.3) collapses to the first-order equations $f' = (n - a) f / r$ and $a' = r(1 - f^2)$.

Expanding the energy (1.1) to quadratic order in the transverse Higgs component $\phi_2$ around $\phi_2 = 0$ decouples the transverse perturbation from the $(\delta\phi_1, \delta A)$ sector completely:
$$E^{(2)}(\phi_2) = \int_{\mathbb{R}^2} \left( |D_A \phi_2|^2 + \beta(f(r)^2 - 1)|\phi_2|^2 \right) d^2 x. \tag{1.4}$$
Decomposing $\phi_2(r, \theta) = \sum_{k \in \mathbb{Z}} e^{i k \theta} u_k(r)$ yields $E^{(2)}(\phi_2) = 2\pi \sum_{k \in \mathbb{Z}} Q_k(u_k)$ in terms of the radial quadratic forms $Q_k(u_k) = \int_0^\infty (|u_k'|^2 + V_k(r)|u_k|^2)\,r\,dr$, associated with the self-adjoint radial Schrödinger operator on $L^2((0,\infty), r\,dr)$ (defined as the Friedrichs extension of the symmetric operator on $C_c^\infty((0,\infty))$):
$$L_k u := -\left(u'' + \frac{1}{r} u'\right) + \left[\frac{(k - a(r))^2}{r^2} + \beta(f(r)^2 - 1)\right] u = \omega^2 u. \tag{1.5}$$
Because $|\phi_2| = 1$ is degenerate with $|\phi_1| = 1$ in the vacuum manifold of (1.1), the effective mass term $\beta(f(r)^2 - 1)$ decays exponentially to $0$ as $r \to \infty$ while $(k - a(r))^2 / r^2 = O(r^{-2})$. Consequently, the essential spectrum of $L_k$ is $[0, \infty)$ with no positive spectral gap for every $\beta > 0$ and every $k \in \mathbb{Z}$. Let $N_k(\beta) \in \mathbb{Z}_{\ge 0}$ denote the radial negative Morse index of $L_k$, defined as the number of negative eigenvalues $\omega^2 < 0$ of $L_k$ on $L^2((0,\infty), r\,dr)$ counted with multiplicity (all simple by Sturm-Liouville theory; since $\phi_2$ is complex, the real field-space Morse index in channel $k$ is $2 N_k(\beta)$).

The linear stability threshold $\beta = 1$ of the embedded semilocal vortex was discovered by Hindmarsh [Hin92] and analyzed in [GOR92, AV00], while the moduli space of zero modes at $\beta = 1$ was classified in [EE07]. In a subsequent study of twisted superconducting semilocal strings, Forgács, Reuillon, and Volkov [FRV06, Section 7, Eq. (7.1)] investigated the same transverse channel equation (1.5) (with $m = k$ and $n a_{\mathrm{ANO}} = a$) and reported that for $\beta > 1$ there exists a single normalizable solution with a negative eigenvalue in the channels considered, while no negative mode exists for $\beta < 1$. The purpose of the present work is to determine the exact threshold kernel, global channel dichotomy, and high-coupling negative Morse index $N_k(\beta)$ rigorously across all $n \ge 1$, $\beta > 0$, and $k \in \mathbb{Z}$, showing in particular that every channel with $|k| < n$ (including negative $k$) undergoes an unbounded logarithmic Efimov-type instability cascade as $\beta \to \infty$.

```{=latex}
\begin{theorem}[Bogomolny threshold kernel at $\beta = 1$]\label{thm.bogomolny}
Let $n \ge 1$ and $\beta = 1$. For every $k \in \mathbb{Z}$, the radial operator $L_k$ in (1.5) factorizes on $C_c^\infty((0,\infty))$ as $L_k = D_k^* D_k$, where
\[
D_k u := u'(r) - \frac{k - a(r)}{r} u(r), \qquad D_k^* v := -\left(v'(r) + \frac{1 + k - a(r)}{r} v(r)\right)
\]
with respect to the measure $r\,dr$. Consequently, $L_k \ge 0$ and $N_k(1) = 0$ for all $k \in \mathbb{Z}$. Moreover, every solution of $D_k u = 0$ on $(0,\infty)$ is a scalar multiple of
\[
\psi_k(r) := r^{k - n} f(r),
\]
which satisfies:
\begin{enumerate}[label=(\arabic*)]
\item For $0 \le k \le n - 2$, $\psi_k \in L^2((0,\infty), r\,dr) \cap H^1_{\mathrm{loc}}(\mathbb{R}^2)$ is a square-integrable zero-energy eigenfunction of $L_k$ (a complex normalizable size/orientation modulus).
\item For $k = n - 1$, $\psi_{n-1}(r) = r^{-1} f(r)$ belongs to $H^1_{\mathrm{loc}}(\mathbb{R}^2)$ with finite Dirichlet energy, satisfies $L_{n-1} \psi_{n-1} = 0$, and fails to lie in $L^2((0,\infty), r\,dr)$ logarithmically ($\int_1^R |\psi_{n-1}|^2 r\,dr \sim \ln R$).
\item For $k = n$, $\psi_n(r) = f(r)$ is bounded on $(0,\infty)$ with $\lim_{r\to\infty} f(r) = 1$, while for $k < 0$ or $k > n$, $\psi_k$ is singular at $r = 0$ or grows unboundedly at infinity, so $\ker_{L^2}(L_k) = \{0\}$ whenever $k < 0$ or $k \ge n - 1$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-bogomolny
label: PROVED
certificate: results/sympy_exact.txt
-->

Next, we classify the global stability boundary and exterior channel dichotomy for every $\beta > 0$.

```{=latex}
\begin{theorem}[Global $\beta \le 1$ stability and exterior channel dichotomy]\label{thm.dichotomy}
Let $n \ge 1$ and $\beta > 0$. Let $q(r) := r f'(r) / f(r)$ be the logarithmic radial slope of the positive monotone Nielsen-Olesen profile $(f, a)$.
\begin{enumerate}[label=(\arabic*)]
\item For every $k \in \mathbb{Z}$ and every $\beta > 0$, the exact log-radius identity
\[
\frac{r^2 L_k(r^{k-n} f)}{r^{k-n} f} = -2(k - n)\left[q(r) - (n - a(r))\right] \qquad (r > 0)
\]
holds pointwise.
\item For all $0 < \beta \le 1$ and all $k \in \mathbb{Z}$, $L_k \ge 0$ in the quadratic-form sense and hence $N_k(\beta) = 0$.
\item For all $\beta > 0$ and all exterior angular channels $|k| \ge n$, $(k - a(r))^2 \ge (n - a(r))^2$ pointwise on $(0,\infty)$, so $L_k \ge L_n \ge 0$ and hence $N_k(\beta) = 0$.
\item For all $\beta > 1$ and all $0 \le k \le n - 1$, $N_k(\beta) \ge 1$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-dichotomy
label: PROVED
certificate: results/sympy_exact.txt
-->

Finally, for every interior channel $|k| < n$ (including negative angular momenta $k < 0$), we determine the exact leading logarithmic growth of $N_k(\beta)$ as $\beta \to \infty$.

```{=latex}
\begin{theorem}[All-channel logarithmic Efimov instability count]\label{thm.efimov}
Fix an integer winding number $n \ge 1$ and any integer angular channel $k$ with $|k| < n$, so that $\mu := \sqrt{n^2 - k^2} > 0$. As $\beta \to \infty$, the negative Morse index $N_k(\beta)$ of $L_k$ satisfies
\[
N_k(\beta) = \frac{\sqrt{n^2 - k^2}}{2\pi}\ln\beta + O_{n,k}(1),
\]
where the remainder $O_{n,k}(1)$ is bounded uniformly for all sufficiently large $\beta$ by a finite constant depending only on $n$ and $k$. In particular, for every $n \ge 1$ and every $k \in \{-(n-1), \dots, n-1\}$, $N_k(\beta) \to \infty$ logarithmically as $\beta \to \infty$.
\end{theorem}
```

<!-- statement
id: thm-efimov
label: PROVED
certificate: results/sympy_exact.txt
-->

Figure 1 illustrates Theorem 1.3 across $n = 1, 2, 3$ and $\beta \in [1.2, 50000]$, showing both the staircase growth of $N_k(\beta)$ for active channels $|k| < n$ (including the delayed births of negative-$k$ channels) and the bounded $O_{n,k}(1)$ remainder across nearly four decades of $\beta$.

![All-channel logarithmic Efimov instability staircase and bounded remainder across winding numbers $n = 1, 2, 3$. Panel (a) shows the negative Morse index $N_k(\beta)$ (step curves) alongside the dashed asymptotic slopes $\sqrt{n^2-k^2}/(2\pi)\,\ln\beta$ for representative active channels $|k| < n$ and the identically zero exterior channels $|k| \ge n$. Panel (b) displays the remainder $N_k(\beta) - \sqrt{n^2-k^2}/(2\pi)\,\ln\beta$ across $\beta \in \lbrack 10, 50000 \rbrack$, confirming uniform boundedness inside the shaded $O_{n,k}(1)$ band.](figures/fig1_efimov_staircase_and_remainder.pdf)

<!-- audio-description
Two-panel figure. Panel (a) plots radial negative Morse index N_k(beta) on a logarithmic beta axis from 1.2 to 50000 for n=1,2,3. Step curves climb logarithmically along dotted asymptotic lines with slope sqrt(n^2-k^2)/(2*pi) for active channels (n=3 k=0 reaching 5, n=2 k=0 reaching 3, n=1 k=0 reaching 2, plus delayed births for n=2 k=-1 at beta near 39.5 and n=3 k=-2 at beta near 170.5), while exterior channels |k| >= n stay flat at 0. Panel (b) plots the remainder N_k(beta) - sqrt(n^2-k^2)*ln(beta)/(2*pi) from beta = 10 to 50000, showing sawtooth curves for all six active channels confined uniformly inside [-2.05, +0.75].
-->

A literature review of the primary references [Hin92, GOR92, AV00, EE07, FRV06] and open queries across arXiv, OpenAlex, Crossref, and GitHub confirms that while the $\beta = 1$ stability boundary and zero modes were established in [Hin92, GOR92, AV00, EE07], and single-mode instability for $\beta > 1$ was reported in [FRV06, Sec. 7, Eq. (7.1)], no matching proof of the all-channel logarithmic Efimov count $\sqrt{n^2 - k^2}/(2\pi)\,\ln\beta + O_{n,k}(1)$ across every $|k| < n$ (including negative $k$) was found in those inspected passages (with [Hin92] checked via bibliographic metadata and the accounts in [AV00, FRV06]).

The rest of the paper is organized as follows. Section 2 proves the operator domain properties, essential spectrum $[0,\infty)$, the Bogomolny factorization (Theorem 1.1), and the global stability dichotomy (Theorem 1.2). Section 3 constructs the transformed log-radius form, proves the core, gauge-envelope, and intermediate Prüfer annulus estimates, and establishes Theorem 1.3. Section 4 records the Lean 4.36.0 formalization, SymPy symbolic verification, 50-digit mpmath checks, and zero-libm C99 numerical diagnostics.

# Bogomolny Threshold Kernel and Stability Dichotomy {#sec.bogomolny}

## Operator Domain, Essential Spectrum, and Core Density {#sec.bogomolny.domain}

Let $\mathcal{H}_k := L^2((0,\infty), r\,dr)$. For each $k \in \mathbb{Z}$, consider the symmetric quadratic form
$$Q_k(u) := \int_0^\infty \left( |u'(r)|^2 + \left[\frac{(k - a(r))^2}{r^2} + \beta(f(r)^2 - 1)\right] |u(r)|^2 \right) r\,dr \tag{2.1}$$
initially defined on $C_c^\infty((0,\infty))$. Because $\beta(f(r)^2 - 1) \ge -\beta$, $Q_k$ is bounded below by $-\beta \|u\|_{\mathcal{H}_k}^2$ and closable; its Friedrichs extension defines the self-adjoint operator $L_k$ on $\mathcal{H}_k$.

```{=latex}
\begin{lemma}[Form core and essential spectrum]\label{lem.ess}
For every $n \ge 1$, $\beta > 0$, and $k \in \mathbb{Z}$:
\begin{enumerate}[label=(\arabic*)]
\item For $k \ne 0$, every $u \in \mathcal{D}(Q_k)$ satisfies $\int_0^1 |u(r)|^2 r^{-1}\,dr < \infty$ (since $a(r) = O(r^2)$ as $r \to 0^+$), whereas for $k = 0$, the point $\{0\}$ has zero $H^1(\mathbb{R}^2)$-capacity; in both cases, $C_c^\infty((0,\infty))$ is a form core for $Q_k$.
\item $\sigma_{\mathrm{ess}}(L_k) = [0, \infty)$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-ess
label: PROVED
-->

```{=latex}
\begin{proof}
For (1), when $k \ne 0$, $a(r) \to 0$ as $r \to 0^+$ gives $(k - a(r))^2 \ge k^2 / 2 > 0$ on $(0, r_0)$ for small $r_0$, so finite form energy forces $\int_0^{r_0} r^{-1} |u|^2\,dr < \infty$. Multiplying $u \in \mathcal{D}(Q_k)$ by a smooth cutoff $\eta_\epsilon(r)$ vanishing on $[0, \epsilon]$ and equal to $1$ on $[2\epsilon, \infty)$ with $|\eta_\epsilon'| \le 2/\epsilon$ satisfies $|\eta_\epsilon'|^2 r \le 4 r/\epsilon^2 \le 16/r$ on $[\epsilon, 2\epsilon]$, producing $\int_\epsilon^{2\epsilon} |\eta_\epsilon'|^2 |u|^2 r\,dr \le 16 \int_\epsilon^{2\epsilon} |u|^2 r^{-1}\,dr \to 0$ as $\epsilon \to 0^+$. For $k = 0$, the radial identification $\mathcal{D}(Q_0) = H^1_{\mathrm{rad}}(\mathbb{R}^2)$ (since $a(r)/r = O(r)$ is bounded) allows truncation $u_M := \operatorname{sgn}(u)\min(|u|, M) \in \mathcal{D}(Q_0)$ with $u_M \to u$ in $H^1(\mathbb{R}^2)$ as $M \to \infty$; for each bounded $u_M$, applying the logarithmic cutoff $\chi_\epsilon(r) = \min(1, \max(0, \frac{\ln(r/\epsilon^2)}{\ln(1/\epsilon)}))$ gives $\int_0^\infty |\chi_\epsilon'|^2 |u_M|^2 r\,dr \le \|u_M\|_{L^\infty}^2 (\ln(1/\epsilon))^{-1} \to 0$ as $\epsilon \to 0^+$, and diagonalizing in $(M, \epsilon)$, truncating at infinity, and mollifying shows $C_c^\infty((0,\infty))$ is dense in $\mathcal{D}(Q_k)$.

For (2), take $\phi_m(r) = (m R_m)^{-1/2} \chi((r - R_m)/m) e^{i\kappa r}$ ($\kappa \ge 0$, $R_m = m^2$, $\chi \in C_c^\infty((-1,1))$ with $\int_{-1}^1 |\chi(t)|^2\,dt = 1$), so $\|\phi_m\|_{\mathcal{H}_k}^2 = 1 + m^{-1}\int_{-1}^1 t |\chi(t)|^2\,dt \to 1$, and set $\tilde{\phi}_m := \phi_m / \|\phi_m\|_{\mathcal{H}_k}$. Because their supports escape to $\infty$, $\tilde{\phi}_m \rightharpoonup 0$ weakly in $\mathcal{H}_k$. Since $f(r)^2 - 1 \to 0$ exponentially as $r \to \infty$ [Plo81, GS00] and $(k - a(r))^2/r^2 = O(r^{-2}) \to 0$, direct differentiation gives $\|(L_k - \kappa^2) \tilde{\phi}_m\|_{\mathcal{H}_k} = O(m^{-1}) + \sup_{r \ge R_m - m} |W_k(r)| \to 0$, proving $[0, \infty) \subset \sigma_{\mathrm{ess}}(L_k)$. Conversely, the potential $W_k(r) := \frac{(k - a(r))^2}{r^2} + \beta(f(r)^2 - 1)$ splits as $W_k = W_{k,+} - W_{k,-}$ with $W_{k,+} \ge 0$ and $0 \le W_{k,-} \le \beta(1 - f(r)^2) \to 0$ exponentially at infinity. By 2D radial Rellich compactness on bounded intervals $(0, R)$ and smallness of $W_{k,-}$ on $[R, \infty)$ for large $R$, $W_{k,-}$ is relatively form-compact with respect to $L_k + W_{k,-} + 1$, so Weyl's essential-spectrum theorem gives $\sigma_{\mathrm{ess}}(L_k) \subset \sigma_{\mathrm{ess}}(L_k + W_{k,-}) \subset [0, \infty)$. Moreover, for fixed $\beta > 0$ and $|k| < n$, since $(k - a(r))^2 \to (n - k)^2 \ge 1$ while $r^2 \beta(1 - f(r)^2) \to 0$ as $r \to \infty$, we may pick $R_{\beta,k} \ge 1$ so $W_k(r) \ge 0$ on $[R_{\beta,k}, \infty)$; negative eigenvalues are then confined by comparison to $(0, R_{\beta,k})$, where $-\Delta_{\mathrm{rad}} - \beta$ has finite negative Morse index.
\end{proof}
```

## Proof of Theorem 1.1: Exact Bogomolny Factorization {#sec.bogomolny.thm1}

In the self-dual limit $\beta = 1$, the first-order Bogomolny equations yield a complete first-order factorization of $L_k$ in every angular channel $k \in \mathbb{Z}$.

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.bogomolny}]
At $\beta = 1$, the positive monotone degree-$n$ vortex satisfies $f' = \frac{n - a}{r} f$ and $a' = r(1 - f^2)$ on $(0,\infty)$ [Bog76, JT80]. Let $u, v \in C_c^\infty((0,\infty))$. Integrating by parts in $\mathcal{H}_k = L^2((0,\infty), r\,dr)$ gives
\[
\langle v, D_k u \rangle_{\mathcal{H}_k} = \int_0^\infty \overline{v} \left(u' - \frac{k - a}{r} u\right) r\,dr = -\int_0^\infty \left(\overline{v}' + \frac{1 + k - a}{r} \overline{v}\right) u \, r\,dr = \langle D_k^* v, u \rangle_{\mathcal{H}_k}.
\]
Expanding $D_k^* D_k u$ on $C_c^\infty((0,\infty))$ and substituting $a'(r) = r(1 - f(r)^2)$ produces
\begin{align*}
D_k^* D_k u &= -\left(\partial_r + \frac{1 + k - a}{r}\right)\left(u' - \frac{k - a}{r} u\right) \\
&= -\left(u'' + \frac{1}{r} u'\right) + \left[\frac{(k - a)^2}{r^2} - \frac{a'}{r}\right] u \\
&= -\left(u'' + \frac{1}{r} u'\right) + \left[\frac{(k - a)^2}{r^2} + (f^2 - 1)\right] u = L_k u.
\end{align*}
Passing to the logarithmic variable $s = \ln r$, the same factorization reads $r^2 D_k^* D_k u = -(\partial_s + k - a)(\partial_s - (k - a)) u = -u_{ss} + [(k-a)^2 + e^{2s}(f^2-1)] u$. Consequently, $Q_k(u) = \|D_k u\|_{\mathcal{H}_k}^2 \ge 0$ for all $u \in C_c^\infty((0,\infty))$, and by Lemma~\ref{lem.ess}(1) for all $u \in \mathcal{D}(Q_k)$, proving $N_k(1) = 0$.

Every zero-energy solution of $D_k u = 0$ on $(0,\infty)$ solves $u'/u = (k - a)/r$. Since $f'/f = (n - a)/r$, we have
\[
\frac{d}{dr}\ln\left(\frac{u(r)}{r^{k-n} f(r)}\right) = \frac{k - a}{r} - \frac{k - n}{r} - \frac{n - a}{r} = 0,
\]
so $u(r)$ is a constant multiple of $\psi_k(r) = r^{k - n} f(r)$. Near $r = 0$, the regular vortex profile obeys $f(r) = c_1 r^n (1 + O(r^2))$ with $c_1 > 0$, so $\psi_k(r) \sim c_1 r^k$ as $r \to 0^+$ (and $\psi_k'(r) \sim k c_1 r^{k-1}$ for $k \ne 0$, while $\psi_0'(r) = O(r)$). Thus $\psi_k \in H^1_{\mathrm{loc}}(\mathbb{R}^2)$ if and only if $k \ge 0$ (for $k < 0$, $\psi_k$ diverges at the origin and is not locally square-integrable on $\mathbb{R}^2$). As $r \to \infty$, $f(r) \to 1$, so $\psi_k(r) \sim r^{k - n}$. Hence $\int_1^\infty |\psi_k(r)|^2 r\,dr < \infty$ if and only if $2(k - n) + 1 < -1$, i.e., $k \le n - 2$. At $k = n - 1$, $\psi_{n-1}(r) = r^{-1} f(r)$ has finite Dirichlet integral $\int_0^\infty (|\psi_{n-1}'|^2 + \frac{(n-1-a)^2}{r^2}|\psi_{n-1}|^2)\,r\,dr < \infty$ and satisfies $D_{n-1}\psi_{n-1} = 0$, while $\int_1^R |\psi_{n-1}|^2 r\,dr \sim \ln R$ diverges logarithmically, making $\psi_{n-1}$ a threshold resonance. At $k = n$, $\psi_n(r) = f(r)$ is bounded with $\lim_{r\to\infty} f(r) = 1$, and for $k > n$, $\psi_k(r) \sim r^{k-n} \to \infty$. Any $u \in \ker_{L^2}(L_k) \subset \mathcal{D}(Q_k)$ satisfies $0 = \langle u, L_k u \rangle = \|D_k u\|_{\mathcal{H}_k}^2$, hence $D_k u = 0$, which excludes nonzero $L^2$ zero modes whenever $k < 0$ or $k \ge n - 1$.
\end{proof}
```

## Proof of Theorem 1.2: Global Stability and Channel Dichotomy {#sec.bogomolny.thm2}

We now pass to the logarithmic coordinate $s = \ln r \in \mathbb{R}$, writing $\partial_s = r \partial_r$ and $q(s) := f_s(s)/f(s) = r f'(r)/f(r)$. Under $r \mapsto s = \ln r$, the radial operator satisfies
$$r^2 L_k u = -u_{ss} + \left[(k - a)^2 + \beta e^{2s}(f^2 - 1)\right] u, \tag{2.2}$$
and the background equations (1.3) become
$$f_{ss} = (n - a)^2 f - \beta e^{2s}(1 - f^2) f, \qquad a_{ss} - 2 a_s = -2(n - a) e^{2s} f^2. \tag{2.3}$$

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.dichotomy}]
For (1), set $\psi_k(s) := e^{(k-n)s} f(s) = r^{k-n} f(r)$. Differentiating twice in $s$ and substituting $f_{ss}$ from (2.3) together with $f_s = q f$ gives
\begin{align*}
\psi_{k,ss} &= e^{(k-n)s}\left[(k - n)^2 f + 2(k - n) f_s + f_{ss}\right] \\
&= \left[(k - n)^2 + 2(k - n) q + (n - a)^2 - \beta e^{2s}(1 - f^2)\right] \psi_k.
\end{align*}
Inserting this into (2.2) and using the elementary identity $(k - a)^2 - (k - n)^2 - (n - a)^2 = 2(k - n)(n - a)$ yields
\[
\frac{r^2 L_k \psi_k}{\psi_k} = (k - a)^2 - (k - n)^2 - (n - a)^2 - 2(k - n) q = -2(k - n)\left[q - (n - a)\right],
\]
proving (1) pointwise on $(0,\infty)$ (since $f(r) > 0$ for all $r > 0$).

For (2), the case $\beta = 1$ is covered by Theorem~\ref{thm.bogomolny}. Let $0 < \beta < 1$. By Proposition 1 of Gustafson and Sigal [GS00, Sec. 2.2] (whose rescaling $t = \sqrt{2}\,r$, $F(t) = f(r)$, $A(t) = a(r)/n$ preserves $q = t F'/F = r f'/f$ and $n(1 - A) = n - a$), the positive monotone degree-$n$ vortex satisfies $q(r) - (n - a(r)) > 0$ for all $r > 0$ whenever $\beta < 1$. By (1), for any $k < n$, the strictly positive function $\psi_k(r) = r^{k-n} f(r) > 0$ obeys $L_k \psi_k = 2(n - k)[q - (n - a)] r^{-2} \psi_k > 0$ on $(0,\infty)$. For any $u \in C_c^\infty((0,\infty))$, writing $u = \psi_k w$ with $w \in C_c^\infty((0,\infty))$ and integrating by parts gives the Agmon ground-state identity
\[
Q_k(u) = \int_0^\infty \left(\psi_k^2 |w'|^2 + \psi_k (L_k \psi_k) |w|^2\right) r\,dr \ge 0.
\]
By Lemma~\ref{lem.ess}(1), $C_c^\infty((0,\infty))$ is a form core for $Q_k$, so $Q_k(u) \ge 0$ for all $u \in \mathcal{D}(Q_k)$, hence $N_k(\beta) = 0$ for all $k < n$. The remaining channels $k \ge n$ follow from (3), proved next.

For (3), let $\beta > 0$ be arbitrary. Because $0 < a(r) < n$ on $(0,\infty)$, any integer $|k| \ge n$ satisfies either $k - n \ge 0$ and $k + n - 2a(r) > 0$, or $k - n < 0$ and $k + n - 2a(r) < 0$. In both cases the exact identity
\[
(k - a(r))^2 - (n - a(r))^2 = (k - n)(k + n - 2a(r)) \ge 0
\]
holds pointwise on $(0,\infty)$. Therefore $Q_k(u) \ge Q_n(u)$ on $C_c^\infty((0,\infty))$ (and $\mathcal{D}(Q_k) \subset \mathcal{D}(Q_n)$). At $k = n$, the strictly positive profile $f(r) > 0$ solves $L_n f = 0$ identically on $(0,\infty)$ by (1.3). Writing $u = f w$ for any $u \in C_c^\infty((0,\infty))$ gives $Q_n(u) = \int_0^\infty f(r)^2 |w'(r)|^2 r\,dr \ge 0$, and by form-core density $Q_n \ge 0$ on $\mathcal{D}(Q_n)$. Thus $Q_k \ge Q_n \ge 0$, so $N_k(\beta) = 0$ for all $|k| \ge n$ and all $\beta > 0$.

For (4), let $\beta > 1$ and $0 \le k \le n - 1$. By Proposition 1 of [GS00, Sec. 2.2], $q(r) - (n - a(r)) < 0$ for all $r > 0$ when $\beta > 1$, so by (1) we have $\psi_k(r) (L_k \psi_k)(r) = -2(n - k)[n - a(r) - q(r)] r^{-2} \psi_k(r)^2 < 0$ strictly on $(0,\infty)$. Near $r = 0$, $\psi_k(r) \sim c_1 r^k$ lies in $H^1_{\mathrm{loc}}(\mathbb{R}^2)$ because $k \ge 0$ (and $\psi_0'(r) = O(r)$). For $R > 1$, define the radial logarithmic cutoff $\eta_R(r)$ equal to $1$ on $[0, R]$, equal to $\frac{\ln(R^2/r)}{\ln R}$ on $[R, R^2]$, and equal to $0$ on $[R^2, \infty)$. Then $\eta_R \psi_k \in \mathcal{D}(Q_k)$, and integrating by parts gives
\[
Q_k(\eta_R \psi_k) = \int_R^{R^2} |\eta_R'(r)|^2 \psi_k(r)^2 r\,dr + \int_0^\infty \eta_R(r)^2 \psi_k(r) (L_k \psi_k)(r) r\,dr.
\]
Since $\psi_k(r) \le C r^{k - n} \le C r^{-1}$ on $[R, R^2]$, the boundary kinetic term is bounded by
\[
\int_R^{R^2} \frac{1}{(r \ln R)^2} (C r^{-1})^2 r\,dr = \frac{C^2}{(\ln R)^2} \int_R^{R^2} \frac{dr}{r^3} \le \frac{C^2}{2 R^2 (\ln R)^2} \to 0 \qquad (R \to \infty)
\]
for $0 \le k \le n - 2$, and even at $k = n - 1$ ($\psi_{n-1}(r) \le C r^{-1}$) by $\frac{C^2}{(\ln R)^2}\int_R^{R^2} r^{-1}\,dr = \frac{C^2}{\ln R} \to 0$. Meanwhile, the second integral decreases monotonically as $R \to \infty$ to a strictly negative value (finite or $-\infty$). Hence $Q_k(\eta_R \psi_k) < 0$ for sufficiently large $R$, and the min-max principle yields $N_k(\beta) \ge 1$.
\end{proof}
```

Figure 2(a) illustrates the sign dichotomy of the Bogomolny defect $w(s) = q(s) - (n - a(s))$ across $\beta = 1$ for $n = 2$, showing $w > 0$ throughout Type I ($\beta < 1$), $w \equiv 0$ at $\beta = 1$, and $w < 0$ throughout Type II ($\beta > 1$).

![Bogomolny defect sign dichotomy and three-region Efimov annulus decomposition. Panel (a) plots the Bogomolny defect $w(s) = q(s) - (n - a(s))$ for $n = 2$ across $\beta \in \{0.3, 0.7, 1.0, 3.0, 30.0\}$, showing strict positivity for $\beta < 1$, exact vanishing at $\beta = 1$, and strict negativity for $\beta > 1$. Panel (b) displays the three-region decomposition of Theorem 1.3 at $n = 2$, $k = -1$, and $\beta = 10^4$, showing the Core ($s \le s_0 + C_2$ with sufficient $C_2 = 1.65$), the Efimov annulus ($s \in \lbrack s_0 + C_2, \ln R \rbrack$) where $V_{\mathrm{eff}}(s)$ sits near the flat plateau $-\mu^2 = -3$, and the positive Exterior region ($s \ge \ln R$), together with the shifted zero-energy mode $u(s)$ on $s \le \ln R$.](figures/fig2_three_region_and_bogomolny.pdf)

<!-- audio-description
Two-panel figure. Panel (a) plots the Bogomolny defect w(s) = q(s) - (n - a(s)) against log-radius s = ln(r) from -8 to 3.2 for n=2. Type I couplings beta=0.3 and 0.7 stay strictly positive peaking near s=1, beta=1.0 lies identically on w=0, and Type II couplings beta=3.0 and 30.0 stay strictly negative dipping to -0.29 and -1.00. Panel (b) shows the three-region decomposition at n=2, k=-1, beta=10^4: shaded blue Core for s <= -3.2, shaded amber Efimov annulus [-3.2, 0.47] where V_eff(s) starts flat at -3 before rising, and shaded green Exterior for s >= 0.47 where V_eff(s) > 0, with the normalized zero-energy mode u(s) plotted up to ln R.
-->

Panel (b) previews the three-region decomposition used in Section 3 to count unstable oscillations across the intermediate annulus.

# Three-Region Efimov Annulus Proof of Theorem 1.3 {#sec.efimov}

Fix $n \ge 1$ and an integer $k$ with $|k| < n$, so that $\mu := \sqrt{n^2 - k^2} > 0$ and $n - k \ge 1$. Throughout this section we take $\beta > 1$ large and write $s_0 := -\frac{1}{2}\ln\beta$.

## Transformed Log-Radius Form and Core Estimate {#sec.efimov.core}

Writing $u(r) = f(r) v(\ln r)$ for $u \in C_c^\infty((0,\infty))$ removes the singular scalar potential $\beta(f^2 - 1)$ through the vortex equation (2.3).

```{=latex}
\begin{lemma}[Transformed log-radius quadratic form]\label{lem.form}
For every $v \in C_c^\infty(\mathbb{R})$ and $u(r) = f(r) v(\ln r)$,
\[
Q_k(u) = \int_{-\infty}^\infty f(e^s)^2 \left[ |v_s(s)|^2 - \left(\mu^2 - 2(n - k) a(e^s)\right) |v(s)|^2 \right] ds,
\]
where $\mu^2 = n^2 - k^2 > 0$. The corresponding zero-energy Euler-Lagrange equation $L_k u = 0$ is
\[
v_{ss} + 2 q(s) v_s + \left(\mu^2 - 2(n - k) a(e^s)\right) v = 0, \qquad q(s) = \frac{f_s(s)}{f(s)}.
\]
\end{lemma}
```

<!-- statement
id: lem-form
label: PROVED
certificate: results/sympy_exact.txt
-->

```{=latex}
\begin{proof}
In $s = \ln r$, $u_s = f_s v + f v_s$, so $|u_s|^2 = f_s^2 |v|^2 + 2 f f_s \operatorname{Re}(\overline{v} v_s) + f^2 |v_s|^2$ (with $2 f f_s \operatorname{Re}(\overline{v} v_s) + f_s^2 |v|^2 = \partial_s(f f_s |v|^2) - f f_{ss} |v|^2$). Integrating $\partial_s(f f_s |v|^2)$ over $\mathbb{R}$ gives zero for $v \in C_c^\infty(\mathbb{R})$. Substituting $f_{ss} = (n - a)^2 f - \beta e^{2s}(1 - f^2) f$ from (2.3) cancels $\beta e^{2s}(f^2 - 1) f^2 |v|^2$ identically and leaves the pointwise coefficient
\[
(k - a)^2 - (n - a)^2 = -\left[(n^2 - k^2) - 2(n - k) a\right] = -\left[\mu^2 - 2(n - k) a\right].
\]
For the ODE, dividing $r^2 L_k(f v) = 0$ by $f > 0$ gives $v_{ss} + 2 (f_s/f) v_s + [(f_{ss}/f) - (k-a)^2 - \beta e^{2s}(f^2 - 1)] v = 0$, and substituting $f_{ss}/f$ yields the stated equation.
\end{proof}
```

We next control the core region $s \le s_0 + C$ uniformly in $\beta$.

```{=latex}
\begin{lemma}[Uniform core bound]\label{lem.core}
For every $n \ge 1$ and $\beta > 1$, the slope $q(s) = f_s(s)/f(s)$ satisfies $0 < q(s) \le n$ and
\[
q_s(s) = (n - a(e^s))^2 - q(s)^2 - \beta e^{2s}(1 - f(e^s)^2).
\]
Consequently, there exist constants $C_n > 0$ and $M_{\mathrm{core}}(n) \in \mathbb{Z}_{\ge 0}$, depending only on $n$ and independent of $\beta > 1$, such that for $s_1(\beta) := s_0 + C_n = -\frac{1}{2}\ln\beta + C_n$ and $r_1(\beta) := e^{s_1(\beta)} = e^{C_n}/\sqrt{\beta}$:
\begin{enumerate}[label=(\arabic*)]
\item $f(r) \ge \frac{1}{2}$ for all $r \ge r_1(\beta)$, and $\int_{s_1(\beta)}^\infty q(s)\,ds \le \ln 2$;
\item the Dirichlet negative Morse index $N_k^{(0, r_1(\beta))}$ of $L_k$ on $(0, r_1(\beta))$ with Dirichlet condition $u(r_1(\beta)) = 0$ satisfies $N_k^{(0, r_1(\beta))} \le M_{\mathrm{core}}(n)$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-core
label: PROVED
-->

```{=latex}
\begin{proof}
Differentiating $q = f_s/f$ via (2.3) gives $q_s = f_{ss}/f - q^2 = (n-a)^2 - q^2 - \beta e^{2s}(1 - f^2)$. Since $f$ is strictly increasing, $q(s) > 0$, with $\lim_{s\to-\infty} q(s) = n$ and $\lim_{s\to\infty} q(s) = 0$. At any interior critical point where $q_s = 0$, $q^2 = (n - a)^2 - \beta e^{2s}(1 - f^2) < n^2$, so $0 < q(s) \le n$ for all $s \in \mathbb{R}$.

Integrating $\beta e^{2s}(1 - f^2) \le n^2 - q_s$ over $[s_0, s_0 + C]$ for any $C > 0$, using $0 \le q \le n$, monotonicity of $f$, and $\beta e^{2s_0} = 1$, gives
\begin{align*}
\left(1 - f(e^{s_0 + C})^2\right) \frac{e^{2C} - 1}{2}
&= \left(1 - f(e^{s_0 + C})^2\right) \int_{s_0}^{s_0 + C} \beta e^{2s}\,ds \\
&\le n^2 C + q(s_0) - q(s_0 + C) \le n^2 C + n.
\end{align*}
Choose $C_n > 0$ independent of $\beta$ large enough that $\frac{2(n^2 C_n + n)}{e^{2 C_n} - 1} \le \frac{3}{4}$. Then $f(r_1(\beta))^2 \ge \frac{1}{4}$, so $f(r) \ge \frac{1}{2}$ for all $r \ge r_1(\beta)$ by monotonicity, and
\[
\int_{s_1(\beta)}^\infty q(s)\,ds = \int_{s_1(\beta)}^\infty \frac{f_s(s)}{f(s)}\,ds = \ln\frac{1}{f(r_1(\beta))} \le \ln 2.
\]
For (2), substitute the rescaled radial variable $\tilde{r} := \sqrt{\beta}\,r \in (0, e^{C_n}]$ into $Q_k$. On $C_c^\infty((0, r_1(\beta)))$ (and its closure with $u(r_1(\beta)) = 0$), writing $\tilde{u}(\tilde{r}) = u(\tilde{r}/\sqrt{\beta})$ yields
\begin{align*}
Q_k(u)
&= \int_0^{e^{C_n}} \left( |\tilde{u}'(\tilde{r})|^2 + \left[\frac{(k - a(\tilde{r}/\sqrt{\beta}))^2}{\tilde{r}^2} + (f(\tilde{r}/\sqrt{\beta})^2 - 1)\right] |\tilde{u}(\tilde{r})|^2 \right) \tilde{r}\,d\tilde{r} \\
&\ge \int_0^{e^{C_n}} \left(|\tilde{u}'|^2 - |\tilde{u}|^2\right) \tilde{r}\,d\tilde{r}.
\end{align*}
The lower-bound operator $-\Delta_{\mathrm{rad}} - 1$ on the fixed disk $B(0, e^{C_n})$ with Dirichlet boundary condition has purely discrete spectrum $\{j_{0,m}^2 e^{-2 C_n} - 1\}_{m \ge 1}$ (where $j_{0,m}$ are the positive zeros of $J_0$), hence a finite number $M_{\mathrm{core}}(n)$ of negative eigenvalues independent of $\beta$. By min-max comparison, $N_k^{(0, r_1(\beta))} \le M_{\mathrm{core}}(n)$.
\end{proof}
```

## Gauge Envelope and Exterior Nonnegativity {#sec.efimov.gauge}

Next we bound the gauge function $a(r)$ from above near $r = 0$ and from below at large $r$ uniformly in $\beta \ge \beta_0(n)$, using exact modified Bessel $K_1$ barriers for $b(r) := n - a(r)$.

```{=latex}
\begin{lemma}[Gauge envelope and exterior positivity]\label{lem.gauge}
Let $b(r) := n - a(r) \in (0, n)$ and let $\beta_0(n) := \max(2, e^{2 C_n})$ so that $r_1(\beta) = e^{C_n}/\sqrt{\beta} \le 1$ (hence $f(r) \ge 1/2$ for all $r \ge 1$) whenever $\beta \ge \beta_0(n)$.
\begin{enumerate}[label=(\arabic*)]
\item For every $\beta > 0$ and every $r > 0$,
\[
b(r) \ge n \sqrt{2}\, r K_1(\sqrt{2}\, r),
\]
so that $\int_0^1 \frac{a(r)}{r}\,dr \le n \int_0^1 \frac{1 - \sqrt{2}\,r K_1(\sqrt{2}\,r)}{r}\,dr < \infty$ uniformly in $\beta > 0$.
\item For every $\beta \ge \beta_0(n)$ and every $r \ge 1$,
\[
b(r) \le n \frac{r K_1(r/\sqrt{2})}{K_1(1/\sqrt{2})}.
\]
In particular, fixing $R = R_{n,k} \ge 1$ independent of $\beta \ge \beta_0(n)$ such that $n \frac{r K_1(r/\sqrt{2})}{K_1(1/\sqrt{2})} \le \frac{n - k}{2}$ for all $r \ge R$, we have $a(r) \ge \frac{n + k}{2}$ on $[R, \infty)$, $\int_{s_1(\beta)}^{\ln R} a(e^s)\,ds \le C_{\mathrm{gauge}}(n, k)$ uniformly in $\beta \ge \beta_0(n)$, and the Dirichlet negative Morse index on $(R, \infty)$ satisfies $N_k^{(R, \infty)} = 0$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-gauge
label: PROVED
certificate: results/sympy_exact.txt
-->

```{=latex}
\begin{proof}
From (1.3), $b = n - a$ satisfies $b'' - \frac{1}{r} b' = 2 f^2 b$ on $(0, \infty)$ with $b(0) = n$ and $b(\infty) = 0$. For any $\alpha > 0$, the modified Bessel function $K_1$ satisfies $K_1'' + \frac{1}{r} K_1' - (1 + r^{-2}) K_1 = 0$, so $\phi_\alpha(r) := \alpha r K_1(\alpha r)$ obeys $\phi_\alpha'' - \frac{1}{r}\phi_\alpha' - \alpha^2 \phi_\alpha = 0$ with $\lim_{r\to 0^+} \phi_\alpha(r) = 1$ and $\lim_{r\to\infty} \phi_\alpha(r) = 0$.

For (1), since $f(r) \le 1$, the difference $d_-(r) := b(r) - n \phi_{\sqrt{2}}(r)$ satisfies $d_-'' - \frac{1}{r} d_-' - 2 d_- = 2(f^2 - 1) b \le 0$ on $(0, \infty)$ with $d_-(0) = 0$ and $d_-(\infty) = 0$. If $d_-$ attained a negative minimum at $r_* \in (0, \infty)$, then $d_-'(r_*) = 0$ and $d_-''(r_*) \ge 0$ would imply $d_-''(r_*) - \frac{1}{r_*} d_-'(r_*) - 2 d_-(r_*) > 0$, a contradiction. Hence $d_- \ge 0$ on $(0,\infty)$, giving $a(r) = n - b(r) \le n(1 - \sqrt{2}\, r K_1(\sqrt{2}\,r))$. Since $1 - x K_1(x) = O(x^2 \ln(1/x))$ as $x \to 0^+$, the integral $I_{\mathrm{gauge}}(0,1) := \int_0^1 \frac{1 - \sqrt{2}\, r K_1(\sqrt{2}\,r)}{r}\,dr$ is finite (numerically $0.469784\dots$) and independent of $\beta$.

For (2), when $\beta \ge \beta_0(n)$, Lemma~\ref{lem.core}(1) ensures $f(r) \ge 1/2$ on $[1, \infty)$, so $2 f(r)^2 \ge 1/2$. Thus $d_+(r) := b(r) - n \phi_{1/\sqrt{2}}(r) / \phi_{1/\sqrt{2}}(1)$ satisfies $d_+'' - \frac{1}{r} d_+' - \frac{1}{2} d_+ = (2 f^2 - \frac{1}{2}) b \ge 0$ on $[1, \infty)$ with $d_+(1) = b(1) - n = -a(1) < 0$ and $d_+(\infty) = 0$. By the maximum principle, $d_+$ cannot attain a positive maximum on $(1, \infty)$, so $d_+ \le 0$ on $[1, \infty)$, proving the upper bound on $b(r)$. Because $r K_1(r/\sqrt{2}) \to 0$ exponentially as $r \to \infty$, we fix $R = R_{n,k} \ge 1$ independent of $\beta$ such that $b(r) \le \frac{n-k}{2}$ (note $n - k \ge 1$) for all $r \ge R$. Then $a(r) = n - b(r) \ge \frac{n + k}{2}$, so
\[
\mu^2 - 2(n - k) a(r) = (n - k)\left[(n + k) - 2 a(r)\right] \le 0 \qquad \forall r \ge R.
\]
By Lemma~\ref{lem.form}, for every $u(r) = f(r) v(\ln r)$ supported in $(R, \infty)$, $Q_k(u) \ge \int_{\ln R}^\infty f(e^s)^2 |v_s(s)|^2\,ds \ge 0$, so $N_k^{(R,\infty)} = 0$. Moreover,
\[
\int_{s_1(\beta)}^{\ln R} a(e^s)\,ds \le \int_{-\infty}^0 a(e^s)\,ds + \int_0^{\ln R} n\,ds \le n I_{\mathrm{gauge}}(0,1) + n \ln R =: C_{\mathrm{gauge}}(n,k)
\]
is bounded uniformly for all $\beta \ge \beta_0(n)$.
\end{proof}
```

## Prüfer Annulus Counting and Proof of Theorem 1.3 {#sec.efimov.prufer}

Figure 2(b) shows the three-region decomposition of the annulus at $n = 2$, $k = -1$, and $\beta = 10^4$, where the transformed potential $V_{\mathrm{eff}}(s) := -[\mu^2 - 2(n-k)a(e^s)]$ stays near the plateau $-\mu^2 = -3$ across $[s_1(\beta), \ln R]$ before crossing zero into the nonnegative exterior.

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.efimov}]
Assume $\beta \ge \beta_0(n)$ with $r_1(\beta) = e^{s_1(\beta)} < R = R_{n,k}$ (enlarging $\beta_0(n)$ if necessary so $s_1(\beta) < \ln R - 1$). Every function $u$ in the form domain $\mathcal{D}(Q_k)$ is continuous on $(0,\infty)$, so imposing the two Dirichlet conditions $u(r_1(\beta)) = 0$ and $u(R) = 0$ defines a closed subspace of $\mathcal{D}(Q_k)$ of codimension $2$. By the min-max / Glazman domain-splitting principle, the total negative Morse index $N_k(\beta)$ satisfies
\[
N_k^{(0, r_1)} + N_k^{(r_1, R)} + N_k^{(R, \infty)} \le N_k(\beta) \le N_k^{(0, r_1)} + N_k^{(r_1, R)} + N_k^{(R, \infty)} + 2.
\]
Applying Lemma~\ref{lem.core}(2) ($0 \le N_k^{(0, r_1)} \le M_{\mathrm{core}}(n)$) and Lemma~\ref{lem.gauge}(2) ($N_k^{(R, \infty)} = 0$) yields
\begin{equation}
N_k^{(r_1, R)} \le N_k(\beta) \le N_k^{(r_1, R)} + M_{\mathrm{core}}(n) + 2. \tag{3.1}
\end{equation}

On the intermediate annulus $s \in [s_1, s_2]$ with $s_1 = s_1(\beta) = -\frac{1}{2}\ln\beta + C_n$ and $s_2 = \ln R_{n,k}$, Lemma~\ref{lem.core}(1) guarantees $f(e^s) \ge 1/2 > 0$. By Lemma~\ref{lem.form}, the map $v \mapsto u = f v$ is a bijection between $H_0^1((s_1, s_2))$ and $H_0^1((r_1, R))$, transforming $Q_k$ into the regular Sturm-Liouville quadratic form $\int_{s_1}^{s_2} f^2(|v_s|^2 - (\mu^2 - 2(n-k)a)|v|^2)\,ds$. Let $v(s)$ solve the zero-energy equation
\[
v_{ss} + 2 q(s) v_s + (\mu^2 - 2(n - k) a(e^s)) v = 0, \qquad v(s_1) = 0, \quad v_s(s_1) = \mu > 0.
\]
By Sturm oscillation theory, $N_k^{(r_1, R)}$ equals the number of zeros of $v(s)$ in the open interval $(s_1, s_2)$. Introduce continuous Prüfer coordinates $(\rho(s), \theta(s))$ on $[s_1, s_2]$ by
\[
v(s) = \rho(s) \sin\theta(s), \qquad \frac{v_s(s)}{\mu} = \rho(s) \cos\theta(s), \qquad \rho(s) > 0, \quad \theta(s_1) = 0.
\]
Differentiating $\theta = \arctan(\mu v / v_s)$ and substituting $v_{ss} = -2 q v_s - (\mu^2 - 2(n-k)a) v$ gives the exact Prüfer phase equation
\[
\theta_s(s) = \frac{v_s^2/\mu - v v_{ss}/\mu}{\rho^2} = \mu + q(s) \sin(2\theta(s)) - \frac{2(n - k) a(e^s)}{\mu} \sin^2\theta(s).
\]
At every zero $s_* \in [s_1, s_2]$ of $v(s)$, we have $\sin\theta(s_*) = 0$ and therefore $\theta_s(s_*) = \mu > 0$, so $\theta(s)$ crosses each integer multiple $m\pi$ ($m \ge 1$) strictly monotonically upward. Hence the number of interior zeros in $(s_1, s_2)$ satisfies
\begin{equation}
\frac{\theta(s_2)}{\pi} - 1 \le N_k^{(r_1, R)} \le \frac{\theta(s_2)}{\pi}. \tag{3.2}
\end{equation}
Finally, since $|\sin(2\theta)| \le 1$, $0 \le \sin^2\theta \le 1$, $q \ge 0$, $a \ge 0$, and $n - k > 0$, we have $|\theta_s(s) - \mu| \le q(s) + \frac{2(n-k)}{\mu} a(e^s)$. Integrating over $[s_1, s_2]$ and applying Lemma~\ref{lem.core}(1) and Lemma~\ref{lem.gauge}(2) gives
\begin{align*}
\left|\theta(s_2) - \mu(s_2 - s_1)\right|
&\le \int_{s_1}^{s_2} q(s)\,ds + \frac{2(n-k)}{\mu} \int_{s_1}^{s_2} a(e^s)\,ds \\
&\le \ln 2 + \frac{2(n-k)}{\mu} C_{\mathrm{gauge}}(n,k) =: E_{\mathrm{Pr}}(n, k).
\end{align*}
Since $s_2 - s_1 = \frac{1}{2}\ln\beta + (\ln R_{n,k} - C_n)$, substituting into (3.2) and (3.1) yields
\begin{align*}
-\left(1 + \frac{\mu |\ln R_{n,k} - C_n| + E_{\mathrm{Pr}}(n,k)}{\pi}\right)
&\le N_k(\beta) - \frac{\mu}{2\pi}\ln\beta \\
&\le M_{\mathrm{core}}(n) + 2 + \frac{\mu |\ln R_{n,k} - C_n| + E_{\mathrm{Pr}}(n,k)}{\pi},
\end{align*}
which establishes $N_k(\beta) = \frac{\sqrt{n^2 - k^2}}{2\pi}\ln\beta + O_{n,k}(1)$ as $\beta \to \infty$.
\end{proof}
```

# Formal Verification, Symbolic Identities, and Numerical Diagnostics {#sec.verif}

## Standalone Lean 4.36.0 Kernel and Symbolic/High-Precision Checks {#sec.verif.lean}

The standalone Lean 4.36.0 development in directory lean (module SemilocalVortex, zero Mathlib dependency, zero sorry, kernel checker exit 0) formalizes all algebraic and Prüfer counting cores over an abstract ordered field interface OrderedFieldOps (and integers) across 49 declarations including helpers, with 11 exported theorems depending on zero axioms and int_mu_sq_pos depending solely on propext and Quot.sound. The Lean proofs explicitly assume the expanded profile derivatives, gauge conservation law, Gustafson-Sigal slope signs, analytic identification of the Prüfer derivative quotient d theta/ds with theta_s, and the six supplied Sturm-Glazman domain-splitting, annulus-count, and phase-error inequalities proved on paper, and verify the exact algebraic identities and conditional counting implication:

- channel_comparison_ge_pos and channel_comparison_le_neg prove the channel comparison $(k - a)^2 \ge (n - a)^2$ for all $|k| \ge n$ when $0 \le a \le n$;
- bogomolny_factorization_identity establishes $r^2 D_k^* D_k u = r^2 L_k u$ at $\beta = 1$ from $a_s = r^2(1 - f^2)$;
- log_radius_supersolution_identity derives $r^2 L_k(r^{k-n}f) = -2(k-n)[q - (n-a)](r^{k-n}f)$, paired with the sign corollaries bogomolny_kernel_vanishes ($\beta = 1$), subcritical_supersolution_pos ($\beta < 1$), and supercritical_negative_test ($\beta > 1$);
- prufer_phase_derivative_identity and transformed_potential_identity derive the algebraic Prüfer quotient formula for $\theta_s$ and the $u = f v$ potential reduction, while prufer_phase_error_bound, efimov_prufer_counting_bound, and int_mu_sq_pos prove $|\theta_s - \mu| \le q + 2(n-k)a/\mu$, the conditional combination of the six splitting/Sturm/phase inequalities, and $n^2 - k^2 > 0$ for $|k| < n$.

In addition, SymPy (verify_sympy_mpmath.py) symbolically verifies all seven exact algebraic and differential identities S1 to S7 (including the modified Bessel $K_1$ barrier ODE $(\alpha r K_1(\alpha r))'' - (\alpha r K_1(\alpha r))'/r = \alpha^2 (\alpha r K_1(\alpha r))$), while working-precision 50-digit mpmath checks evaluate the small-argument integral $I_{\mathrm{gauge}}(0,1) \approx 0.46978428534764136136$, the exact Bessel envelope radii $R_{n,k}$ (e.g., $R_{1,0} \approx 2.35429$, $R_{2,-1} \approx 1.59743$), and the binary64 constants $\ln 2$ and $\pi$, confirming containment of every C99 remainder interval conditional on the computed Morse counts.

## Zero-Libm C99 Diagnostics, Birth Thresholds, and Sabotage Suite {#sec.verif.c99}

To cross-check Theorems 1.1 to 1.3 numerically and locate finite-$\beta$ mode births without relying on libm or hardware square-root instructions, we built a standalone C99 certifier (cert_semilocal.c and sl_interval.h) compiled under strict deterministic flags (standard C99, warnings as errors, fast-math and FP contraction disabled, rounding-math enabled, FMA and x87 disabled, no builtins or math-errno). Disassembly and ELF inspection via objdump, readelf, and ldd confirm zero FMA, zero hardware square-root, zero x87 instructions, zero ELF libm linkage, and zero ldd libm linkage on all uninstrumented binaries (only the UBSan+ASan runtime links libm indirectly via ldd while retaining zero FMA/hwsqrt/x87 and zero ELF libm dependency). The solver saves and restores the full incoming 32-bit MXCSR register around RC = +infinity interval blocks (certifying iv_sqrt with downward-square upper bounds and upward-square lower bounds) and checks full interior and boundary BVP residuals post-update. In the executed parity runs (recorded in the parity log and SHA-256 manifest), output is byte-identical across nine compiler builds: GCC 13.3.0 (-O0, -O2, -O3, and UBSan+ASan), GCC 15.2.0 (-O0, -O2, -O3, and UBSan+ASan), and Clang 21.1.8 (-O2).

Table 1 summarizes the zero-crossing birth thresholds $\beta_m^{(n,k)}$ (where the $m$-th negative mode of channel $(n, k)$ enters via exterior Robin matching $u_s(s_{\max}) + |n - k| u(s_{\max}) = 0$), comparing the C99 block-Thomas/RK4 two-grid $O(h^2)$ Richardson-extrapolated values ($N = 1600$ vs $N = 2400$, $(9 r_{2400} - 4 r_{1600})/5$) against independent working-precision Python NumPy Lobatto-IIIA and Gauss-Legendre-6 (GL6) calculations on log-radius interval $[-15, 3.5]$. Because finite-$\beta$ continuation monotonicity is not proved analytically here, Table 1 provides numerical diagnostics rather than certified global uniqueness of finite-$\beta$ crossings.

| Channel $(n, k)$ | Birth $m$ | $\mu = \sqrt{n^2 - k^2}$ | C99 ($N = 2400$) | Richardson | Lobatto-GL6 |
|:---|:---:|---:|---:|---:|---:|
| $(1, 0)$ | 2 | $1.00000000$ | $2981.65135292$ | $2981.69342817$ | $2981.69344602$ |
| $(2, -1)$ | 1 | $1.73205081$ | $39.50091658$ | $39.50177654$ | $39.50177645$ |
| $(2, 0)$ | 2 | $2.00000000$ | $134.15751355$ | $134.15871307$ | $134.15871407$ |
| $(2, +1)$ | 2 | $1.73205081$ | $404.12873163$ | $404.13118031$ | $404.13118528$ |
| $(3, -2)$ | 1 | $2.23606798$ | $170.51597401$ | $170.52054114$ | $170.52053983$ |
| $(3, -1)$ | 1 | $2.82842712$ | $15.91088863$ | $15.91132759$ | $15.91132766$ |

: Numerical mode-birth thresholds $\beta_m^{(n,k)}$ comparing zero-libm C99 ($N = 2400$ and two-grid $O(h^2)$ Richardson extrapolation) against independent working-precision Lobatto-IIIA/GL6 root-finding.

Table 2 records the Efimov negative Morse indices $N_k(\beta)$ and SSE MXCSR outward-rounded 6-decimal remainder enclosures $N_k(\beta) - \frac{\sqrt{n^2-k^2}}{2\pi}\ln\beta$ across $n = 1, 2, 3$ and $\beta \in [10, 50000]$, alongside the numerical exterior check $N_{\pm n}(\beta) = 0$ on the boundary channels $k = \pm n$ (where at $k = +n$, $m = |n - k| = 0$ has free asymptotic solutions $A + B s$ with bounded branch $B = 0$ and the C99 test checks only the interior zero count $N_{+n} = 0$) and all subcritical couplings $\beta \in \{0.2, 0.5, 0.9\}$. Six paired negative-control sabotage mutants (S1 potential sign flip, S2 dropped exterior Robin matching against same-grid baseline at $\beta = 2980$, S3 wrong winding $n \mapsto n - 1$ consistently in BVP and tail, S4 negated channel $k \mapsto -k$, S5 doubled Efimov slope $\mu/\pi$, and S6 genuine MXCSR RC = -infinity rounding fault) are all rejected (6/6 pass).

| $n$ | Active ($|k| < n$) | Max $N_k$ | Remainder $[10, 50000]$ | $k = \pm n$ |
|:---:|:-----------------|:-------------------:|------------------------:|:---------:|
| $1$ | $k = 0$ | $2$ | $[-0.099404,\; +0.725748]$ | $0^*$ |
| $2$ | $k \in \{-1, 0, +1\}$ | $(2, 3, 3)$ | $[-1.207071,\; +0.365260]$ | $0^*$ |
| $3$ | $k \in \{-2, \dots, +2\}$ | $(2, 4, 5, 4, 3)$ | $[-1.850557,\; +0.180554]$ | $0^*$ |

: Summary of Efimov counts $N_k(\beta)$ and outward-rounded 6-decimal remainder enclosures across $\beta \in \{10, 30, 50, 100, 300, 1000, 3000, 10000, 30000, 50000\}$ from c99_cert_O2.txt. Asterisk ($0^*$) indicates $N_{\pm n}(\beta) = 0$ across all ten sampled couplings (matching Theorem 1.2(3)).

All tabulated entries match the certified outputs in results/c99_cert_O2.txt and confirm zero exterior or subcritical instabilities.

# Scope and consequences {#sec.scope}

We have established the exact Bogomolny threshold kernel at $\beta = 1$, the global stability dichotomy for $\beta \le 1$ and exterior channels $|k| \ge n$, and the all-channel logarithmic Efimov instability count $N_k(\beta) = \sqrt{n^2 - k^2}/(2\pi)\,\ln\beta + O_{n,k}(1)$ as $\beta \to \infty$ for every $|k| < n$ (including negative angular momenta $k < 0$). In particular, the embedded degree-$n$ Nielsen-Olesen vortex develops arbitrarily many radial transverse instabilities in all $2n - 1$ channels $|k| < n$ at large coupling, directly correcting the single-negative-mode statement in [FRV06, Sec. 7, Eq. (7.1)].

Three scope boundaries define the limits of these results. First, Theorem 1.3 provides an asymptotic count with a bounded $O_{n,k}(1)$ remainder as $\beta \to \infty$; properties beyond the Prüfer remainder bound, such as monotonic eigenvalue crossings or exact threshold spacing, are not claimed here. Second, the spectral analysis treats only the linearized transverse $\phi_2$ operator $L_k$ around $\phi_2 = 0$ rather than nonlinear bifurcating branches or the coupled $(\delta\phi_1, \delta A)$ sector. Third, the finite-$\beta$ threshold values in Table 1 are working-precision numerical diagnostics and do not carry certified computer-assisted global uniqueness across $\beta \in (1, \infty)$.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/semilocal-vortex-efimov-instability-count (DOI: 10.5281/zenodo.25774940). The standalone C99 certifier (cert_semilocal.c and sl_interval.h) builds with zero libm, zero FMA, zero hardware square-root, and zero x87 instructions under deterministic C99 flags. Executing bash verify.sh runs all SymPy symbolic identities, 50-digit mpmath containment and Lobatto-IIIA/GL6 cross-checks, boundary hypothesis scans, C99 -O0/-O2/UBSan+ASan parity and 6/6 sabotage checks, binary ELF/disassembly audits, and SHA-256 verification against results/SHA256SUMS; inside directory lean, lake build, lake env leanchecker SemilocalVortex, and lake env lean AxiomsCheck.lean replay the Lean 4.36.0 kernel.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Stephen Gustafson and Israel Michael Sigal for their vortex profile inequality and stability framework in [GS00], and to Peter Forgács, Sébastien Reuillon, and Mikhail S. Volkov for the transverse semilocal bifurcation analysis in [FRV06], whose threshold equation motivated this logarithmic instability count.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Qwen (Alibaba) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, Lean 4 formalization, C99 verification, figures, literature search and drafting.

# References {#sec.references .unnumbered}

**[AV00]** A. Achúcarro and T. Vachaspati, *Semilocal and electroweak strings*, Phys. Rept. **327** (2000), 347-426, arXiv:hep-ph/9904229.

**[BC89]** M. S. Berger and Y.-Y. Chen, *Symmetric vortices for the Ginzberg-Landau equations of superconductivity and the nonlinear desingularization phenomenon*, J. Funct. Anal. **82** (1989), 259-295, doi:10.1016/0022-1236(89)90071-2.

**[Bog76]** E. B. Bogomolny, *Stability of classical solutions*, Sov. J. Nucl. Phys. **24** (1976), 449-454.

**[EE07]** M. Eto, J. Evslin, K. Konishi, G. Marmorini, M. Nitta, K. Ohashi, W. Vinci, and N. Yokoi, *On the moduli space of semilocal strings and lumps*, Phys. Rev. D **76** (2007), 105002, arXiv:0704.2218, doi:10.1103/PhysRevD.76.105002.

**[FRV06]** P. Forgács, S. Reuillon, and M. S. Volkov, *Twisted Superconducting Semilocal Strings*, Nucl. Phys. B **751** (2006), 390-418, arXiv:hep-th/0602175, doi:10.1016/j.nuclphysb.2006.06.016.

**[GOR92]** G. W. Gibbons, M. E. Ortiz, F. Ruiz Ruiz, and T. M. Samols, *Semilocal strings and monopoles*, Nucl. Phys. B **385** (1992), 127-144, arXiv:hep-th/9203023, doi:10.1016/0550-3213(92)90097-U.

**[GS00]** S. Gustafson and I. M. Sigal, *The Stability of Magnetic Vortices*, Commun. Math. Phys. **212** (2000), 257-275, arXiv:math/9904158.

**[Hin92]** M. Hindmarsh, *Existence and stability of semilocal strings*, Phys. Rev. Lett. **68** (1992), 1263-1266, doi:10.1103/PhysRevLett.68.1263.

**[JT80]** A. Jaffe and C. Taubes, *Vortices and Monopoles*, Birkhäuser, Boston, 1980.

**[NO73]** H. B. Nielsen and P. Olesen, *Vortex-line models for dual strings*, Nucl. Phys. B **61** (1973), 45-61, doi:10.1016/0550-3213(73)90350-7.

**[Plo81]** B. Plohr, *The behavior at infinity of isotropic vortices and monopoles*, J. Math. Phys. **22** (1981), 2184-2190, doi:10.1063/1.524774.

**[VA91]** T. Vachaspati and A. Achúcarro, *Semilocal cosmic strings*, Phys. Rev. D **44** (1991), 3067-3071, doi:10.1103/PhysRevD.44.3067.
