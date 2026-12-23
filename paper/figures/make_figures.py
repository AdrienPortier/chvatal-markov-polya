"""Generate the illustrative overview (fig_overview.pdf).

Usage:
    python make_figures.py [output_dir]

Defaults to the directory containing this script.
This figure illustrates Theorem 1.2; it is not used in any proof.
"""
import math
import os
import sys
from math import exp, lgamma
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))


def bb_cdf_at_mean(n, m, rho):
    if m == 0 or m == n:
        return 1.0
    a = m / rho
    b = (n - m) / rho
    c0 = lgamma(n + 1) + lgamma(a + b) - lgamma(a + b + n) - lgamma(a) - lgamma(b)
    tot = 0.0
    for k in range(m + 1):
        lp = c0 - lgamma(k + 1) - lgamma(n - k + 1) + lgamma(a + k) + lgamma(b + n - k)
        tot += exp(lp)
    return tot


def hyp_cdf_at_mean(n, m, N):
    K = m * N // n
    den = math.comb(N, n)
    return sum(math.comb(K, k) * math.comb(N - K, n - k) for k in range(m + 1)) / den


def bin_cdf_at_mean(n, m):
    p = m / n
    return sum(math.comb(n, k) * (p ** k) * ((1 - p) ** (n - k)) for k in range(m + 1))


def main():
    plt.rcParams.update({
        "font.family": "serif",
        "mathtext.fontset": "cm",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#555555",
        "xtick.color": "#444444",
        "ytick.color": "#444444",
        "savefig.bbox": "tight",
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.9))

    n = 30
    ms = np.arange(1, n)
    curves = [
        (r"Hypergeometric ($\rho = -1/2$, $N=2n$)", [hyp_cdf_at_mean(n, m, 60) for m in ms], "#6BAED6", "o"),
        (r"Hypergeometric ($\rho = -1/5$, $N=5n$)", [hyp_cdf_at_mean(n, m, 150) for m in ms], "#2171B5", "o"),
        (r"Binomial ($\rho = 0$)", [bin_cdf_at_mean(n, m) for m in ms], "#08306B", "s"),
        (r"Beta-binomial ($\rho = 1/2$)", [bb_cdf_at_mean(n, m, 0.5) for m in ms], "#E67E22", "^"),
        (r"Beta-binomial ($\rho = 1.2 \geq 1$)", [bb_cdf_at_mean(n, m, 1.2) for m in ms], "#C0392B", "D"),
    ]

    for label, vals, col, mk in curves:
        ax1.plot(ms, vals, color=col, lw=1.7, marker=mk, ms=3.2, label=label)
        ax1.plot([0, 1], [1.0, vals[0]], color=col, lw=1.1, ls=":", alpha=0.8)
        ax1.plot([n - 1, n], [vals[-1], 1.0], color=col, lw=1.1, ls=":", alpha=0.8)
        imin = int(np.argmin(vals))
        ax1.scatter([ms[imin]], [vals[imin]], s=78, facecolors="none", edgecolors="black", linewidths=1.35, zorder=6)

    ax1.scatter([0, n], [1.0, 1.0], color="#333333", s=26, zorder=7)
    ax1.annotate(
        r"$P=1$ ($m=0,n$)",
        xy=(n - 0.3, 1.0),
        xytext=(23.8, 1.005),
        fontsize=8.0,
        color="#444444",
        ha="center",
        va="center",
        arrowprops=dict(arrowstyle="->", color="#666666", lw=0.8),
    )

    ax1.set_xlabel(r"Integer mean $m = E[X]$ ($n = 30$)", fontsize=9.8)
    ax1.set_ylabel(r"$P(X_m \leq m)$", fontsize=9.8)
    ax1.set_title("Unimodal profiles across all branches", fontsize=10.2, pad=8)
    ax1.grid(True, color="#E5E5E5", lw=0.7)
    ax1.legend(frameon=False, fontsize=7.9, loc="upper center", bbox_to_anchor=(0.48, 0.90))
    ax1.set_xlim(-0.8, 30.8)
    ax1.set_ylim(0.45, 1.05)

    # Right panel: minimizer proportion m*/n vs rho on [-0.5, 1.5]
    # For the hypergeometric points we take N = d*n (so n | N and the admissible step is a = 1).
    ds = [2, 3, 4, 5, 6, 8, 10, 15, 20, 30]
    rhos_hyp = [-1.0 / d for d in ds]
    m_hyp = [ms[int(np.argmin([hyp_cdf_at_mean(n, m, n * d) for m in ms]))] / n for d in ds]

    rhos_bb = np.linspace(0.05, 1.45, 29)
    m_bb = [ms[int(np.argmin([bb_cdf_at_mean(n, m, r) for m in ms]))] / n for r in rhos_bb]

    r_line = np.linspace(-0.5, 1.0, 200)
    ax2.fill_between(
        r_line,
        (2 + r_line) / 3 - 1 / n,
        np.minimum(1.0, (2 + r_line) / 3 + 1 / n),
        color="#DCEAF7",
        alpha=0.80,
        label=r"Localization band $(m_\rho \pm 1)/n$",
    )
    ax2.plot(r_line, (2 + r_line) / 3, color="#E6550D", lw=2.0, label=r"Target $(2+\rho)/3$ ($\rho < 1$)")
    ax2.plot([1.0, 1.5], [(n - 1) / n, (n - 1) / n], color="#C0392B", lw=2.0, ls="--",
             label=r"Exact $(n-1)/n$ ($\rho \geq 1$)")
    ax2.axvline(0.0, color="#999999", lw=0.8, ls=":")
    ax2.axvline(1.0, color="#999999", lw=0.8, ls=":")

    ax2.scatter(rhos_hyp, m_hyp, color="#2171B5", s=24, zorder=5, label=r"Hypergeometric ($c=-1$)")
    ax2.scatter([0.0], [20 / 30], color="#08306B", marker="s", s=36, zorder=6, label=r"Binomial ($c=0$)")
    ax2.scatter(rhos_bb, m_bb, color="#E67E22", s=24, marker="^", zorder=5, label=r"Beta-binomial ($c>0$)")

    ax2.set_xlabel(r"Reinforcement ratio $\rho = nc/N$", fontsize=9.8)
    ax2.set_ylabel(r"Minimizer proportion $m^\star / n$ ($n = 30$)", fontsize=9.8)
    ax2.set_title(r"Minimizer location across $\rho \in [-1/2, 1.5]$", fontsize=10.2, pad=8)
    ax2.grid(True, color="#E5E5E5", lw=0.7)
    ax2.legend(frameon=False, fontsize=7.8, loc="lower right")
    ax2.set_xlim(-0.55, 1.50)
    ax2.set_ylim(0.45, 1.03)

    fig.tight_layout()
    out_pdf = os.path.join(OUT, "fig_overview.pdf")
    fig.savefig(out_pdf, facecolor="white")
    plt.close(fig)
    print(f"Saved {out_pdf}")


if __name__ == "__main__":
    main()
