"""Shared matrix drawing for Figures 3 and 4."""
from matplotlib.colors import Normalize
from common import plt, np, stars

OUTCOMES = ["log_sufficiency_ratio", "sufficiency_gap", "sufficiency_deficit"]
TITLES = ["Sufficiency ratio", "Sufficiency gap", "Sufficiency deficit"]
INK = ["#2166ac", "#d84b37", "#7451a3"]


def matrix(ax, estimates, tests, row_labels, col_labels, limit, decimals, title, colour):
    norm = Normalize(-limit, limit, clip=True)
    cmap = plt.get_cmap("RdBu_r")
    if not np.isfinite(estimates).all() or not np.isfinite(tests).all():
        raise ValueError("Missing estimates or significance values")
    im = ax.imshow(estimates, aspect="auto", norm=norm, cmap=cmap)
    ax.set_xticks(range(len(col_labels)), col_labels, fontsize=10)
    ax.set_yticks(range(len(row_labels)), row_labels, fontsize=11)
    ax.tick_params(top=False, labeltop=True, bottom=False, labelbottom=False, length=0, pad=8)
    ax.set_title(title, color=colour, fontsize=15, pad=17)
    ax.spines[:].set_visible(False)
    for i,j in np.ndindex(estimates.shape):
        v = estimates[i,j]
        bg = cmap(norm(v))
        fg = "white" if np.dot(bg[:3],[.299,.587,.114]) < .57 else "#192531"
        label = "OS" if abs(v)>100 else f"{v:+.{decimals}f}"
        ax.text(j,i+.04,label, ha="center", va="center", color=fg, weight="bold", fontsize=11)
        symbol = stars(tests[i,j])
        if symbol:
            ax.text(j+.46,i-.47,symbol,ha="right",va="top",color="#bc202b",fontsize=10,
                    weight="bold", bbox=dict(boxstyle="square,pad=.02",fc="white",ec="none",alpha=.87))
    for edge in np.arange(.5,len(row_labels),1):
        ax.axhline(edge, color="white", lw=1.5)
    for edge in np.arange(.5,len(col_labels),1):
        ax.axvline(edge, color="white", lw=1.5)
    ax.figure.colorbar(im, ax=ax, orientation="horizontal", shrink=.92,
                       fraction=.065, pad=.055, aspect=30, extend="both")
