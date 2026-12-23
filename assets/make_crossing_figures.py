"""Generate the two README illustrations of the cell criterion.

Usage:
    python make_crossing_figures.py [output_dir]

fig_crossing.png: hypergeometric case, N = 3n.
fig_bb_crossing.png: beta-binomial case, rho = 1/2.
The sample sizes are chosen so that the minimizer falls on either side of
the target, or on it.  All values are computed in exact rational arithmetic;
the figures are not used in any proof.
"""
import os
import sys
from fractions import Fraction as F
from math import comb

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
BLUE, ORANGE, DARK, BAND, OLIVE = "#2171B5", "#E6550D", "#333333", "#FFF2B2", "#8A6D00"
SIZES = (10, 110, 900)


def rising(x, r):
    p = 1
    for i in range(r):
        p *= x + i
    return p


def cdf(n, k, theta, alpha):
    """P(BB(n; k theta, (n-k) theta + alpha) <= k) for integer theta."""
    if k in (0, n):
        return F(1)
    a, b = k * theta, (n - k) * theta + alpha
    left, right = [1], [1]
    for i in range(k):
        left.append(left[-1] * (a + i))
    for i in range(n):
        right.append(right[-1] * (b + i))
    return F(sum(comb(n, x) * left[x] * right[n - x] for x in range(k + 1)), rising(a + b, n))


def cell_ratio(n, k, theta, alpha, step):
    """J_k from Lemma 3.3, where step = Q_{k+1} - Q_k = D_k (1 - J_k)."""
    r = n - 1 - k
    d = F(comb(n, k + 1) * rising((k + 1) * theta, k + 1) * rising(r * theta + alpha, r),
          rising(n * theta + alpha, n))
    return 1 - step / d


def draw(theta, alpha, target, symbol, jname, title, name):
    fig, axes = plt.subplots(2, 3, figsize=(10.72, 5.63), gridspec_kw={"height_ratios": [1.25, 1]})
    for col, n in enumerate(SIZES):
        kappa = target(n)
        mid = round(kappa)
        ks = list(range(max(1, mid - 4), min(n - 1, mid + 4) + 1))
        p = {k: cdf(n, k, theta, alpha) for k in ks}
        best = min(ks, key=p.get)
        assert abs(best - kappa) < 1
        ax, bx = axes[0, col], axes[1, col]
        lo, hi = float(min(p.values())), float(max(p.values()))
        span = hi - lo
        for a in (ax, bx):
            a.axvspan(float(kappa) - 1, float(kappa) + 1, color=BAND, lw=0, zorder=0)
            a.axvline(float(kappa), color=DARK, ls="--", lw=1.2, zorder=2)
            a.set_xticks(ks)
            a.set_xlim(ks[0] - 0.5, ks[-1] + 0.5)
            a.grid(True, color="#EAEAEA", lw=0.8)
            a.set_axisbelow(True)
        for k in ks[:-1]:
            ax.annotate("", xy=(k + 1, float(p[k + 1])), xytext=(k, float(p[k])),
                        arrowprops=dict(arrowstyle="-|>", lw=1.7, mutation_scale=10, shrinkA=4, shrinkB=4,
                                        color=BLUE if p[k + 1] < p[k] else ORANGE), zorder=3)
        ax.plot(ks, [float(p[k]) for k in ks], "o", color=DARK, ms=5, zorder=4)
        ax.plot([best], [lo], "o", mfc="none", mec="black", mew=1.7, ms=13, zorder=5)
        ax.set_ylim(lo - 0.30 * span, hi + 0.30 * span)
        ax.set_yticklabels([])
        ax.tick_params(axis="y", length=0)
        label = f"{int(kappa)}" if kappa.denominator == 1 else f"{float(kappa):.2f}"
        ax.text(float(kappa), hi + 0.22 * span, rf"${symbol} = {label}$", ha="center", va="center", fontsize=8.5,
                bbox=dict(fc="white", ec="none", boxstyle="round,pad=0.25"), zorder=6)
        y = lo - 0.20 * span
        ax.annotate("", xy=(float(kappa) - 1, y), xytext=(float(kappa) + 1, y),
                    arrowprops=dict(arrowstyle="<->", color=OLIVE, lw=1.4, shrinkA=0, shrinkB=0))
        for s in (-0.5, 0.5):
            ax.text(float(kappa) + s, y + 0.015 * span, "1", color=OLIVE, ha="center", va="bottom", fontsize=8.5)
        ax.set_title(rf"$n = {n}$", fontsize=10)
        ax.text(0.02, 0.02, f"min = {lo:.5f}", transform=ax.transAxes, fontsize=8, color="#555555")
        for k in ks[:-1]:
            v = float(n * (cell_ratio(n, k, theta, alpha, p[k + 1] - p[k]) - 1))
            bx.bar(k + 0.5, v, width=0.7, color=BLUE if v > 0 else ORANGE, zorder=3)
        bx.axhline(0, color="#444444", lw=1.1, zorder=4)
        m = max(abs(v) for v in bx.get_ylim())
        bx.set_ylim(-m * 1.1, m * 1.1)
        bx.yaxis.set_major_locator(MaxNLocator(5))
        bx.ticklabel_format(axis="y", style="sci", scilimits=(-2, 3))
        bx.set_xlabel(r"mean $k$", fontsize=9.5)
        print(name, n, label, best, f"{lo:.7f}")
    axes[0, 0].set_ylabel(r"$P(X_k \leq k)$ (zoom)", fontsize=9.5)
    axes[1, 0].set_ylabel(rf"$n({jname} - 1)$" + "\n" + r"(bar $> 0 \Leftrightarrow$ goes down)", fontsize=9.5)
    handles = [Line2D([], [], color=BLUE, lw=1.7, marker=">", ms=6), Line2D([], [], color=ORANGE, lw=1.7, marker=">", ms=6),
               Line2D([], [], color="black", marker="o", mfc="none", mew=1.6, ms=10, ls=""),
               Line2D([], [], color=DARK, ls="--", lw=1.2), Patch(fc=BAND)]
    fig.legend(handles, ["goes down to the next mean", "goes up to the next mean", r"minimizer $k^\star$",
                         rf"target ${symbol}$", rf"window $({symbol}-1,\, {symbol}+1)$: at most two integers"],
               ncol=5, frameon=False, fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, 0.955))
    fig.suptitle(title, fontsize=10.8, y=0.99)
    fig.tight_layout(rect=(0, 0, 1, 0.925))
    fig.savefig(os.path.join(OUT, name), dpi=200, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "axes.spines.top": False,
                         "axes.spines.right": False, "axes.edgecolor": "#555555",
                         "xtick.color": "#444444", "ytick.color": "#444444"})
    draw(2, 1, lambda n: F(5 * n, 9), r"\kappa", "J_k",
         r"Hypergeometric, $N = 3n$: the minimizer is always within one step of $\kappa = 5n/9$", "fig_crossing.png")
    draw(2, 0, lambda n: F(5 * n, 6), r"\tilde{\kappa}", r"\tilde{J}_k",
         r"Beta-binomial, $\rho = 1/2$: the minimizer is always within one step of $\tilde{\kappa} = 5n/6$", "fig_bb_crossing.png")
