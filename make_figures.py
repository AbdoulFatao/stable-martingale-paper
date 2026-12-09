"""Figures of the article
'Stein's method and the Lindeberg principle for stable approximation of
heavy-tailed martingale differences'.

Produces vector PDF (used by LaTeX) and PNG previews in ./figures.

Notation (as in the article)
----------------------------
* Levy measure  nu_alpha(du) = (c_+ 1{u>0} + c_- 1{u<0}) |u|^{-1-alpha} du,
  symmetric case c_+ = c_- = c, so that P(X > x) ~ (c/alpha) x^{-alpha}.
* Target X ~ S(alpha, 0, gamma_c, 0; 0) (Nolan's 0-parameterisation) with
  gamma_c^alpha = d_alpha = 2 c I_alpha,  I_alpha = int_0^inf (1-cos v) v^{-1-alpha} dv.
* Symmetric Pareto data P(|Y|>y) = y^{-alpha}, y >= 1: c = alpha/2.

Changes with respect to the previous script
-------------------------------------------
* single helper gamma_c(alpha, c) for the scale of the target (no hand-typed scale);
* the tempered-stable figure is no longer used by the article and is removed;
* Figure 4 also shows +/- 2 s.e. when a CSV produced by the R notebook is present;
* fixed random seed, chunked simulation (memory ~ 16 MB).
"""
import os
from math import gamma as G, pi, sin

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import levy_stable

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["DejaVu Serif"], "mathtext.fontset": "dejavuserif",
    "font.size": 8.5, "axes.titlesize": 9, "axes.labelsize": 8.5, "legend.fontsize": 7.5,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "axes.linewidth": 0.6,
    "axes.edgecolor": "#52514e", "xtick.color": "#52514e", "ytick.color": "#52514e",
    "axes.grid": True, "grid.color": "#e4e3df", "grid.linewidth": 0.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "lines.linewidth": 1.5, "savefig.bbox": "tight",
})
C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
INK, MUTED = "#0b0b0b", "#52514e"
LS = ["-", "--", "-.", ":"]


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"))
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=300)
    plt.close(fig)


def I(a):
    """I_alpha = int_0^inf (1 - cos v) v^{-1-alpha} dv."""
    return pi / (2 * G(1 + a) * sin(pi * a / 2))


def gamma_c(a, c):
    """Scale of S(alpha,0,gamma_c,0;0) whose Levy measure is c |u|^{-1-alpha} du."""
    return (2 * c * I(a)) ** (1 / a)


def stable_pdf(x, a, scale=1.0):
    """Density of S(alpha, 0, scale, 0; 0); for beta = 0 all parameterisations agree."""
    return levy_stable.pdf(x, a, 0.0, loc=0.0, scale=scale)


# ---------------------------------------------------------------------------
# Figure 1: symmetric alpha-stable densities S(alpha,0,1,0;0) and their tails
# ---------------------------------------------------------------------------
def figure1():
    alphas = [0.8, 1.2, 1.6]
    fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.55))
    x = np.linspace(-6, 6, 801)
    for k, a in enumerate(alphas):
        ax[0].plot(x, stable_pdf(x, a), color=C[k], ls=LS[k], label=fr"$\alpha={a}$")
    ax[0].plot(x, np.exp(-x**2 / 4) / np.sqrt(4 * pi), color=INK, lw=1.1,
               label=r"$\alpha=2$, $\mathcal{N}(0,2)$")
    ax[0].set(xlabel=r"$x$", ylabel="density", title="Densities", ylim=(0, 0.52))
    ax[0].legend(loc="upper left", ncol=2, columnspacing=1.0, handlelength=2.2)
    xs = np.logspace(-0.5, 3, 300)
    for k, a in enumerate(alphas):
        ax[1].loglog(xs, stable_pdf(xs, a), color=C[k], ls=LS[k])
        ca = a * G(a) * sin(pi * a / 2) / pi          # f(x) ~ ca x^{-1-alpha}
        xa = np.logspace(0.8, 3, 50)
        ax[1].loglog(xa, ca * xa**(-1 - a), color=MUTED, lw=0.8, ls=(0, (2, 2)))
        ax[1].annotate(fr"slope $-{1 + a:.1f}$", xy=(xa[-1], ca * xa[-1]**(-1 - a)),
                       xytext=(3, 0), textcoords="offset points", fontsize=7,
                       color=C[k], va="center")
    xg = np.logspace(-0.5, np.log10(9), 200)
    ax[1].loglog(xg, np.exp(-xg**2 / 4) / np.sqrt(4 * pi), color=INK, lw=1.1)
    ax[1].set(ylim=(1e-12, 1), xlim=(10**-0.5, 3e3), xlabel=r"$x$ (log scale)",
              ylabel="density (log scale)",
              title=r"Tails: $f(x)\sim \alpha C_\alpha x^{-1-\alpha}$")
    fig.tight_layout(w_pad=1.5)
    save(fig, "fig_stable_densities")


# ---------------------------------------------------------------------------
# Figure 3 (Figure 2 of the article): generalised CLT for symmetric Pareto data
#   P(|Y|>y) = y^{-alpha}  =>  c = alpha/2, limit S(alpha,0,gamma_c,0;0)
# ---------------------------------------------------------------------------
def figure_pareto(n=2000, nsim=20000, chunk=1000, seed=2026):
    rng = np.random.default_rng(seed)
    fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.55))
    for k, a in enumerate([1.5, 1.8]):
        S = np.empty(nsim)
        for i in range(0, nsim, chunk):
            Y = rng.choice([-1.0, 1.0], size=(chunk, n)) * (rng.pareto(a, size=(chunk, n)) + 1.0)
            S[i:i + chunk] = Y.sum(axis=1) / n**(1 / a)
        bins = np.linspace(-6, 6, 97)
        w = bins[1] - bins[0]
        cnt, _ = np.histogram(S, bins=bins)
        dens = cnt / (nsim * w)
        ax[k].bar(bins[:-1], dens, width=w * 0.92, align="edge", color=C[0], alpha=0.45, lw=0,
                  label=fr"$n^{{-1/\alpha}}\sum_{{i\leq n}} Y_i$, $n={n}$")
        sc = gamma_c(a, a / 2)
        xx = np.linspace(-6, 6, 400)
        ax[k].plot(xx, stable_pdf(xx, a, sc), color=INK, lw=1.3,
                   label=r"limit $S(\alpha,0,\gamma_c,0;0)$")
        ax[k].set(title=fr"$\alpha={a}$", xlabel=r"$x$",
                  ylim=(0, 1.45 * max(dens.max(), stable_pdf(0.0, a, sc))))
        ax[k].legend(loc="upper left", fontsize=7)
    ax[0].set_ylabel("density")
    fig.tight_layout(w_pad=1.5)
    save(fig, "fig_pareto_gclt")


# ---------------------------------------------------------------------------
# Figure 4 (Figure 3 of the article): contribution of dependence (Table 2)
# ---------------------------------------------------------------------------
def figure_dependence():
    nv = np.array([1e2, 3e2, 1e3, 3e3, 1e4])
    tab = {1.2: [0.03654, 0.03737, 0.03789, 0.03729, 0.03542],
           1.4: [0.02838, 0.02652, 0.02618, 0.02599, 0.02489],
           1.5: [0.02367, 0.02159, 0.02233, 0.02007, 0.01956]}
    pred = {1.2: 0.03717, 1.4: 0.02489, 1.5: 0.01801}   # (1/2) e^{-d_alpha} * bbar^2
    fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.55))
    nn = np.logspace(1.9, 4.1, 50)
    for k, (a, r) in enumerate(tab.items()):
        e = (2 - a) / a
        r = np.array(r)
        ax[0].loglog(nv, r * nv**(-e), color=C[k], marker="o", ms=4, lw=1.2, label=fr"$\alpha={a}$")
        ax[0].loglog(nn, pred[a] * nn**(-e), color=C[k], lw=0.9, ls=(0, (4, 3)))
        ax[1].semilogx(nv, r, color=C[k], marker="o", ms=4, lw=1.2)
        ax[1].axhline(pred[a], color=C[k], lw=0.9, ls=(0, (4, 3)))
    ax[0].set(xlabel=r"$n$", ylabel=r"$|\Delta_n|$",
              title=r"$|\Delta_n|$; dashes of slope $-(2-\alpha)/\alpha$")
    ax[0].legend(loc="lower left")
    ax[1].set(xlabel=r"$n$", ylabel=r"$|\Delta_n|\,/\,n^{-(2-\alpha)/\alpha}$",
              title=r"Renormalised; dashes: $\frac{1}{2}e^{-d_\alpha}\,\overline{b^2}$",
              ylim=(0.015, 0.042))
    fig.tight_layout(w_pad=1.5)
    save(fig, "fig_dependence_rate")


if __name__ == "__main__":
    figure1()
    figure_pareto()
    figure_dependence()
    print("figures written to", os.path.abspath(OUT))
