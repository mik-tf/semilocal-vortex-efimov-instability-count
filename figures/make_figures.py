#!/usr/bin/env python3
"""Generate publication-grade vector PDF/PNG figures for:
  2D Semilocal Vortex Transverse Spectrum: Bogomolny Threshold Kernel,
  Stability Dichotomy, and All-Channel Logarithmic Efimov Instability Count.

Outputs:
  figures/fig1_efimov_staircase_and_remainder.pdf (and .png)
  figures/fig2_three_region_and_bogomolny.pdf (and .png)
  intro/figures/fig1_semilocal_efimov_overview.pdf (and .png)
"""

import math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_bvp, solve_ivp
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = Path(__file__).resolve().parent
INTRO_FIG_DIR = ROOT / "intro" / "figures"
INTRO_FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.labelsize": 10.0,
    "axes.titlesize": 10.0,
    "legend.fontsize": 7.6,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def solve_vortex_s(n_wind, beta, s_min=-13.0, s_max=3.5, prev_sol=None):
    s_grid = np.linspace(s_min, s_max, 500)
    if prev_sol is not None:
        y_init = prev_sol.sol(s_grid)
    else:
        r = np.exp(s_grid)
        sb = math.sqrt(beta)
        f_init = (sb * r / np.sqrt(1.0 + beta * r ** 2)) ** n_wind
        a_init = n_wind * (r ** 2 / (1.0 + r ** 2))
        y_init = np.vstack([f_init, np.gradient(f_init, s_grid), a_init, np.gradient(a_init, s_grid)])

    def ode(s_val, y):
        f_v, fs_v, a_v, as_v = y
        r2 = np.exp(2.0 * np.clip(s_val, -30.0, 10.0))
        return np.vstack([
            fs_v,
            ((n_wind - a_v) ** 2) * f_v - beta * r2 * (1.0 - f_v ** 2) * f_v,
            as_v,
            2.0 * as_v - 2.0 * (n_wind - a_v) * r2 * (f_v ** 2),
        ])

    def bc(ya, yb):
        return np.array([
            ya[1] - n_wind * ya[0],
            ya[3] - 2.0 * ya[2],
            yb[0] - 1.0,
            yb[2] - n_wind,
        ])

    sol = solve_bvp(ode, bc, s_grid, y_init, tol=1e-8, max_nodes=25000)
    if not sol.success:
        raise RuntimeError(f"solve_bvp failed at n={n_wind}, beta={beta}: {sol.message}")
    return sol


def count_neg_modes(sol, n_wind, beta, k_ch, s_min=-13.0, s_max=3.4):
    def rhs_s(s_val, y):
        u_v, us_v = y
        f_v, _, a_v, _ = sol.sol(s_val)
        return [us_v, ((k_ch - a_v) ** 2 + beta * math.exp(2.0 * s_val) * (f_v ** 2 - 1.0)) * u_v]

    ak = abs(k_ch)
    y0 = [1.0, float(ak)] if ak == 0 else [math.exp(ak * s_min), ak * math.exp(ak * s_min)]
    s_eval = np.linspace(s_min, s_max, 2500)
    res = solve_ivp(rhs_s, [s_min, s_max], y0, method="DOP853", t_eval=s_eval,
                    rtol=1e-10, atol=1e-12, first_step=0.01, max_step=0.04)
    u = res.y[0]
    zeros = int(np.sum(u[:-1] * u[1:] <= 0))
    m = abs(n_wind - k_ch)
    tv = res.y[1, -1] + m * u[-1]
    nk = zeros + (1 if (m > 0 and ((-1) ** zeros) * tv < 0) else 0)
    return nk


def make_fig1():
    betas = np.geomspace(1.2, 50000.0, 55)
    # Include key points around births for crisp staircases
    extra = np.array([15.5, 16.2, 39.0, 40.0, 133.5, 135.0, 169.5, 171.5, 403.0, 405.5, 2975.0, 2990.0])
    betas = np.unique(np.sort(np.concatenate([betas, extra])))

    data = {1: {0: [], 1: []}, 2: {-1: [], 0: [], 1: [], 2: []}, 3: {-2: [], -1: [], 0: [], 1: [], 2: [], 3: []}}
    prev_sols = {1: None, 2: None, 3: None}
    for b in betas:
        for n_w in (1, 2, 3):
            sol = solve_vortex_s(n_w, float(b), prev_sol=prev_sols[n_w])
            prev_sols[n_w] = sol
            for k_c in data[n_w]:
                data[n_w][k_c].append(count_neg_modes(sol, n_w, float(b), k_c))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=200)

    # Panel (a): Efimov staircases vs asymptotic slope
    styles = [
        (3, 0,  "#1b4f72", "-",  r"$n=3,\, k=0$ ($\mu = 3$)"),
        (3, -2, "#2874a6", "--", r"$n=3,\, k=-2$ ($\mu = \sqrt{5}$)"),
        (2, 0,  "#b03a2e", "-",  r"$n=2,\, k=0$ ($\mu = 2$)"),
        (2, -1, "#d35400", "--", r"$n=2,\, k=-1$ ($\mu = \sqrt{3}$)"),
        (1, 0,  "#196f3d", "-",  r"$n=1,\, k=0$ ($\mu = 1$)"),
        (2, 2,  "#7f8c8d", ":",  r"$|k| \geq n$ ($N_k \equiv 0$)"),
    ]
    for n_w, k_c, col, ls, lab in styles:
        ys = np.array(data[n_w][k_c], dtype=float)
        ax1.step(betas, ys, where="post", color=col, linestyle=ls, linewidth=1.7, label=lab)
        if abs(k_c) < n_w and (n_w, k_c) in [(3, 0), (2, 0), (1, 0)]:
            mu = math.sqrt(n_w * n_w - k_c * k_c)
            ax1.plot(betas, mu * np.log(betas) / (2.0 * math.pi), color=col,
                     linestyle=":", linewidth=1.0, alpha=0.75)

    ax1.set_xscale("log")
    ax1.set_xlim(1.2, 55000.0)
    ax1.set_ylim(-0.25, 5.5)
    ax1.set_xlabel(r"Coupling $\beta$ (log scale)")
    ax1.set_ylabel(r"Radial negative Morse index $N_k(\beta)$")
    ax1.set_title("(a) All-channel logarithmic Efimov staircase")
    ax1.grid(True, which="both", linestyle=":", alpha=0.35)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel (b): Remainder R_{n,k}(beta) = N_k(beta) - mu ln(beta)/(2 pi) for beta >= 10
    mask = betas >= 10.0
    b_rem = betas[mask]
    rem_curves = [
        (1, 0,  "#196f3d", "-",  r"$n=1,\, k=0$"),
        (2, 0,  "#b03a2e", "-",  r"$n=2,\, k=0$"),
        (2, -1, "#d35400", "--", r"$n=2,\, k=-1$"),
        (3, 0,  "#1b4f72", "-",  r"$n=3,\, k=0$"),
        (3, -1, "#5b2c6f", "-.", r"$n=3,\, k=-1$"),
        (3, -2, "#2874a6", "--", r"$n=3,\, k=-2$"),
    ]
    for n_w, k_c, col, ls, lab in rem_curves:
        ys = np.array(data[n_w][k_c], dtype=float)[mask]
        mu = math.sqrt(n_w * n_w - k_c * k_c)
        rem = ys - mu * np.log(b_rem) / (2.0 * math.pi)
        ax2.plot(b_rem, rem, color=col, linestyle=ls, linewidth=1.4, label=lab)

    ax2.axhline(0.0, color="#2c3e50", linewidth=0.8, linestyle="-")
    ax2.axhspan(-2.0, 1.0, color="#aeb6bf", alpha=0.14)
    ax2.set_xscale("log")
    ax2.set_xlim(10.0, 55000.0)
    ax2.set_ylim(-2.2, 1.55)
    ax2.set_xlabel(r"Coupling $\beta$ (log scale)")
    ax2.set_ylabel(r"Remainder $N_k(\beta) - \frac{\sqrt{n^2-k^2}}{2\pi}\ln\beta$")
    ax2.set_title(r"(b) Bounded $O_{n,k}(1)$ remainder across $[10, 50000]$")
    ax2.grid(True, which="both", linestyle=":", alpha=0.35)
    ax2.legend(loc="upper left", ncol=3, frameon=True, framealpha=0.92)

    plt.tight_layout(pad=1.2)
    for ext in ("pdf", "png"):
        fig.savefig(FIG_DIR / f"fig1_efimov_staircase_and_remainder.{ext}", bbox_inches="tight")
    plt.close(fig)
    return betas, data


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=200)

    # Panel (a): Bogomolny defect w(s) = q(s) - (n - a(s)) for n=2
    s_plot = np.linspace(-8.0, 3.4, 500)
    curves = [
        (0.3, "#1f618d", "-",  r"$\beta = 0.3$ (Type I, $w > 0$)"),
        (0.7, "#2e86c1", "--", r"$\beta = 0.7$ (Type I, $w > 0$)"),
        (1.0, "#111111", "-",  r"$\beta = 1.0$ (Bogomolny, $w \equiv 0$)"),
        (3.0, "#d35400", "--", r"$\beta = 3.0$ (Type II, $w < 0$)"),
        (30.0, "#922b21", "-", r"$\beta = 30.0$ (Type II, $w < 0$)"),
    ]
    for b_val, col, ls, lab in curves:
        sol = solve_vortex_s(2, b_val)
        f, fs, a, _ = sol.sol(s_plot)
        w = fs / f - (2.0 - a)
        ax1.plot(s_plot, w, color=col, linestyle=ls, linewidth=1.6, label=lab)

    ax1.set_xlim(-8.0, 3.2)
    ax1.set_ylim(-1.12, 0.38)
    ax1.set_xlabel(r"Logarithmic radius $s = \ln r$")
    ax1.set_ylabel(r"Bogomolny defect $w(s) = q(s) - (n - a(s))$")
    ax1.set_title(r"(a) Exact Bogomolny defect sign dichotomy ($n=2$)")
    ax1.grid(True, linestyle=":", alpha=0.35)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92)

    # Panel (b): Three-region Efimov annulus for n=2, k=-1, beta=10^4
    beta_big = 10000.0
    n_w, k_c = 2, -1
    mu2 = float(n_w * n_w - k_c * k_c)  # 3.0
    sol = solve_vortex_s(n_w, beta_big, s_min=-12.0, s_max=3.5)
    s_grid = np.linspace(-10.0, 2.5, 1200)
    f_v, _, a_v, _ = sol.sol(s_grid)
    v_eff = -(mu2 - 2.0 * (n_w - k_c) * a_v)

    # Compute zero-energy radial mode u(s) and normalize cleanly without clipping
    def rhs_s(s_val, y):
        u_v, us_v = y
        fv, _, av, _ = sol.sol(s_val)
        return [us_v, ((k_c - av) ** 2 + beta_big * math.exp(2.0 * s_val) * (fv ** 2 - 1.0)) * u_v]

    res = solve_ivp(rhs_s, [-10.0, 2.5], [math.exp(-10.0), math.exp(-10.0)],
                    method="DOP853", t_eval=s_grid, rtol=1e-10, atol=1e-12, first_step=0.01, max_step=0.03)
    s0 = -0.5 * math.log(beta_big)  # ~ -4.605
    # C_2 = 1.65 satisfies 2*(4*C_2 + 2)/(exp(2*C_2) - 1) ~ 0.659 <= 3/4 (Lemma 3.2)
    s1 = s0 + 1.65
    s2 = math.log(1.6)  # ~ 0.47
    ann_mask = s_grid <= s2
    u_ann = res.y[0][ann_mask]
    u_ann = 0.85 * u_ann / np.max(np.abs(u_ann))

    ax2.axvspan(-10.0, s1, color="#5dade2", alpha=0.14)
    ax2.axvspan(s1, s2, color="#f5b041", alpha=0.16)
    ax2.axvspan(s2, 2.5, color="#abebc6", alpha=0.18)
    ax2.axvline(s1, color="#2e86c1", linestyle=":", linewidth=1.1)
    ax2.axvline(s2, color="#1e8449", linestyle=":", linewidth=1.1)
    ax2.axhline(0.0, color="#555555", linestyle="-", linewidth=0.7)
    ax2.axhline(-mu2, color="#7f8c8d", linestyle="--", linewidth=1.0, label=r"$-\mu^2 = -(n^2 - k^2) = -3$")

    ax2.plot(s_grid, v_eff, color="#922b21", linewidth=1.8, label=r"Effective annulus potential $V_{\mathrm{eff}}(s)$")
    ax2.plot(s_grid[ann_mask], u_ann - 1.5, color="#1b4f72", linewidth=1.5,
             label=r"Zero-energy mode $u(s)$ on $s \leq \ln R$")

    ax2.text(-6.8, 2.95, "Core\n$s \\leq s_0 + C$", ha="center", va="top", fontsize=8.0, color="#1b4f72")
    ax2.text(-1.6, 2.95, "Efimov annulus\n$[s_0 + C, \\ln R]$", ha="center", va="top", fontsize=8.0, color="#9c640c")
    ax2.text(1.5, 2.95, "Exterior\n$s \\geq \\ln R$", ha="center", va="top", fontsize=8.0, color="#196f3d")

    ax2.set_xlim(-10.0, 2.5)
    ax2.set_ylim(-3.55, 3.25)
    ax2.set_xlabel(r"Logarithmic radius $s = \ln r$")
    ax2.set_ylabel(r"Transformed potential $V_{\mathrm{eff}}(s)$")
    ax2.set_title(r"(b) Three-region annulus decomposition ($n=2,\, k=-1,\, \beta=10^4$)")
    ax2.grid(True, linestyle=":", alpha=0.35)
    ax2.legend(loc="center left", frameon=True, framealpha=0.92)

    plt.tight_layout(pad=1.2)
    for ext in ("pdf", "png"):
        fig.savefig(FIG_DIR / f"fig2_three_region_and_bogomolny.{ext}", bbox_inches="tight")
    plt.close(fig)


def make_intro_fig(betas, data):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.2), dpi=200)

    # Panel (a): Effective s-potential r^2 V_0(r) for n=1, k=0 at beta=1, 100, 10000
    s_grid = np.linspace(-8.0, 2.5, 800)
    for b_val, col, ls, lab in [
        (1.0, "#111111", "-", r"$\beta = 1$ (Bogomolny threshold)"),
        (100.0, "#2874a6", "--", r"$\beta = 100$"),
        (10000.0, "#b03a2e", "-", r"$\beta = 10^4$ (Efimov plateau $\approx -1$)"),
    ]:
        sol = solve_vortex_s(1, b_val, s_min=-12.0, s_max=3.5)
        f, _, a, _ = sol.sol(s_grid)
        V_s = a ** 2 + b_val * np.exp(2.0 * s_grid) * (f ** 2 - 1.0)
        ax1.plot(s_grid, V_s, color=col, linestyle=ls, linewidth=1.6, label=lab)

    ax1.axhline(0.0, color="#666666", linewidth=0.7)
    ax1.axhline(-1.0, color="#7f8c8d", linestyle=":", linewidth=1.0)
    ax1.set_xlim(-8.0, 2.5)
    ax1.set_ylim(-1.62, 1.15)
    ax1.set_xlabel(r"Logarithmic radius $s = \ln r$")
    ax1.set_ylabel(r"Effective log-radius potential $r^2 V_0(r)$")
    ax1.set_title(r"(a) Opening of the $-n^2/r^2$ Efimov well ($n=1, k=0$)")
    ax1.grid(True, linestyle=":", alpha=0.35)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel (b): n=2 all channels N_k(beta)
    for k_c, col, ls, lab in [
        (0,  "#b03a2e", "-",  r"$k = 0$ ($\mu = 2$)"),
        (1,  "#2874a6", "-",  r"$k = +1$ ($\mu = \sqrt{3}$)"),
        (-1, "#d35400", "--", r"$k = -1$ (first birth $\beta_c \approx 39.50$)"),
        (2,  "#7f8c8d", ":",  r"$|k| \geq 2$ ($N_k \equiv 0$)"),
    ]:
        ax2.step(betas, np.array(data[2][k_c], dtype=float), where="post",
                 color=col, linestyle=ls, linewidth=1.7, label=lab)

    ax2.set_xscale("log")
    ax2.set_xlim(1.2, 55000.0)
    ax2.set_ylim(-0.2, 3.8)
    ax2.set_xlabel(r"Coupling $\beta$ (log scale)")
    ax2.set_ylabel(r"Unstable radial modes $N_k(\beta)$")
    ax2.set_title(r"(b) Degree-2 ($n=2$) instability cascade across channels")
    ax2.grid(True, which="both", linestyle=":", alpha=0.35)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92)

    plt.tight_layout(pad=1.2)
    for ext in ("pdf", "png"):
        fig.savefig(INTRO_FIG_DIR / f"fig1_semilocal_efimov_overview.{ext}", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    b_arr, d_map = make_fig1()
    make_fig2()
    make_intro_fig(b_arr, d_map)
    print("Generated all figures successfully.")
